"""On-disk part store: annotate against a library without holding it in memory.

A parsed pySBOL2 Document costs roughly 15-20x its XML in RAM, but annotation
only needs the full SBOL of the handful of parts the aligner actually hits.
Everything else it needs from the library -- identity, roles, sequence, sub-part
links -- is a row of plain data.

``PartStore.build`` streams the library XML once with lxml (no pySBOL2
Document is built) and writes a single SQLite file:

* ``features``: one row per library feature (the same set, in the same order,
  as ``FeatureLibrary.features``) with the metadata and nucleotides the
  annotator, pruner and short-feature matcher read.
* ``objects``: one row per ComponentDefinition and Sequence holding that
  object's own triples (it and the child objects it owns) as compressed
  RDF/XML, plus the URIs it references (its sequences and the definitions of
  its sub-components).

At annotation time ``StoreFeatureLibrary`` answers the read-only
``FeatureLibrary`` interface from that file. When a part is hit, its fragment
and the fragments it references, transitively, are loaded into a small working
Document, so ``FeatureLibrary.copy_component_definition`` sees the same objects
it would have found in the full library Document.
"""
import json
import logging
import os
import sqlite3
import threading
import zlib

import rdflib
import sbol2
from Bio.Seq import Seq
from lxml import etree

from .Feature import Feature
from .SBOLXMLReader import (SBOLXMLReader, wrap_fragment, RDF, SBOL, DCTERMS, PROV,
                            COMPONENT_DEFINITION, SEQUENCE, COMPONENT, OWNED_TYPES)

SCHEMA_VERSION = '1'

_SCHEMA = """
CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE features (
    ord INTEGER PRIMARY KEY,
    identity TEXT NOT NULL UNIQUE,
    display_id TEXT,
    name TEXT,
    roles TEXT NOT NULL,
    sub_identities TEXT NOT NULL,
    parent_identities TEXT NOT NULL,
    nucleotides TEXT NOT NULL,
    length INTEGER NOT NULL,
    cds_id TEXT UNIQUE
);
CREATE INDEX features_length ON features (length);
CREATE INDEX features_name ON features (name);
CREATE TABLE objects (
    identity TEXT PRIMARY KEY,
    refs TEXT NOT NULL,
    fragment BLOB NOT NULL
);
"""


IUPAC_DNA = sbol2.SBOL_ENCODING_IUPAC
SO_CDS = 'http://identifiers.org/so/SO:0000316'


def _clark(namespace, local):
    return f'{{{namespace}}}{local}'


_DISPLAY_ID = _clark(SBOL, 'displayId')
_TITLE = _clark(DCTERMS, 'title')
_DESCRIPTION = _clark(DCTERMS, 'description')
_TYPE = _clark(SBOL, 'type')
_ROLE = _clark(SBOL, 'role')
_SEQUENCE = _clark(SBOL, 'sequence')
_DEFINITION = _clark(SBOL, 'definition')
_ELEMENTS = _clark(SBOL, 'elements')
_ENCODING = _clark(SBOL, 'encoding')
_DERIVED_FROM = _clark(PROV, 'wasDerivedFrom')

_BUILD_SCHEMA = """
CREATE TEMP TABLE doc_elements (ord INTEGER PRIMARY KEY, identity TEXT NOT NULL, xml BLOB NOT NULL);
CREATE INDEX temp.doc_elements_identity ON doc_elements (identity);
CREATE TEMP TABLE doc_children (identity TEXT PRIMARY KEY, xml BLOB NOT NULL);
CREATE TEMP TABLE doc_sequences (identity TEXT PRIMARY KEY, elements TEXT NOT NULL);
"""


class _open_or_none:
    def __init__(self, path):
        self.path = path
        self.file = None

    def __enter__(self):
        if self.path:
            self.file = open(self.path, 'w')
        return self.file

    def __exit__(self, *exc):
        if self.file:
            self.file.close()


class _Definition:
    __slots__ = ('identity', 'display_id', 'name', 'description', 'types', 'roles',
                 'sequences', 'components', 'derived_from')


class _Sequence:
    __slots__ = ('identity', 'display_id', 'encoding')


class _StoreBuilder:
    """Fill a part store one library document at a time.

    Per document it reproduces what the pySBOL2 path did over a loaded
    Document: FeatureLibrary's feature list (DNA definitions with a DNA
    sequence in the same document, first document wins on a duplicate, then a
    generated ``<displayId>_comp`` definition for every DNA sequence no
    definition uses) and FeatureExtractor's FASTA records and CDS numbering
    (every DNA definition with a sequence, duplicates included). Element
    order is document order, which is the order pySBOL2 lists objects in.

    The XML of the current document's objects is staged in temporary tables,
    so memory holds one document's definition metadata, not its sequences.
    """

    def __init__(self, conn, fasta=None, protein_fasta=None):
        self.conn = conn
        self.fasta = fasta
        self.protein_fasta = protein_fasta
        self.logger = logging.getLogger('synbict')
        self.feature_ids = set()
        self.feature_count = 0
        self.max_length = 0
        self.object_count = 0
        self.cds_counter = 1
        self.id_cds_map = {}
        conn.executescript(_SCHEMA)
        conn.executescript(_BUILD_SCHEMA)

    # One document ----------------------------------------------------------

    def add_document(self, source):
        reader = SBOLXMLReader(source)
        definitions = {}      # identity -> _Definition, in document order
        sequences = {}        # identity -> _Sequence, in document order
        component_definitions = {}   # flat Component URI -> its definition
        identities = set()    # every top-level identity, for _comp clashes
        has_children = False

        for obj in reader:
            identities.add(obj.identity)
            if COMPONENT_DEFINITION in obj.types:
                if obj.identity not in definitions:
                    definitions[obj.identity] = self._definition(obj)
                self._stage(obj)
            elif SEQUENCE in obj.types:
                if obj.identity not in sequences:
                    sequences[obj.identity] = self._sequence(obj)
                self._stage(obj)
            elif obj.types & OWNED_TYPES:
                has_children = True
                if COMPONENT in obj.types:
                    definition = obj.resources(_DEFINITION)
                    if definition:
                        component_definitions[obj.identity] = definition[0]
                self.conn.execute('INSERT OR IGNORE INTO doc_children VALUES (?, ?)',
                                  (obj.identity, obj.xml()))

        for definition in definitions.values():
            definition.components = [d if d is not None else component_definitions.get(uri)
                                     for d, uri in definition.components]
            definition.components = [d for d in definition.components if d is not None]

        self._add_features(definitions, sequences, identities)
        self._add_objects(definitions, sequences, has_children, reader.base)

        self.conn.execute('DELETE FROM doc_elements')
        self.conn.execute('DELETE FROM doc_children')
        self.conn.execute('DELETE FROM doc_sequences')

    def _stage(self, obj):
        self.conn.execute('INSERT INTO doc_elements (identity, xml) VALUES (?, ?)',
                          (obj.identity, obj.xml()))

    @staticmethod
    def _definition(obj):
        d = _Definition()
        d.identity = obj.identity
        d.display_id = obj.literal(_DISPLAY_ID)
        d.name = obj.literal(_TITLE)
        d.description = obj.literal(_DESCRIPTION)
        d.types = obj.resources(_TYPE)
        d.roles = obj.resources(_ROLE)
        d.sequences = obj.resources(_SEQUENCE)
        d.components = obj.components()
        d.derived_from = obj.resources(_DERIVED_FROM)
        return d

    def _sequence(self, obj):
        s = _Sequence()
        s.identity = obj.identity
        s.display_id = obj.literal(_DISPLAY_ID)
        encoding = obj.resources(_ENCODING)
        s.encoding = encoding[0] if encoding else None
        self.conn.execute('INSERT OR IGNORE INTO doc_sequences VALUES (?, ?)',
                          (obj.identity, obj.literal(_ELEMENTS) or ''))
        return s

    def _elements(self, identity):
        return self.conn.execute('SELECT elements FROM doc_sequences WHERE identity = ?',
                                 (identity,)).fetchone()[0]

    # Features, FASTA, CDS ---------------------------------------------------

    def _add_features(self, definitions, sequences, identities):
        used_sequences = set()
        for d in definitions.values():
            if sbol2.BIOPAX_DNA not in d.types:
                continue
            dna = [s for s in d.sequences if s in sequences and sequences[s].encoding == IUPAC_DNA]
            used_sequences.update(dna)
            nucleotides = self._elements(dna[0]) if dna else None
            if nucleotides is not None:
                self._write_fasta(d.identity, nucleotides)
                if d.roles and d.roles[0] == SO_CDS:
                    self._write_protein(d, nucleotides)
            if d.identity in self.feature_ids:
                continue
            if nucleotides is None:
                self.logger.warning('%s not loaded since its DNA sequence was not found', d.identity)
                continue
            self._insert_feature(d.identity, d.display_id, d.name, d.roles, d.components,
                                 d.derived_from, nucleotides)

        # FeatureLibrary gives every DNA sequence no definition uses a
        # definition of its own, so it can be annotated too.
        for s in sequences.values():
            if s.identity in used_sequences or s.encoding != IUPAC_DNA:
                continue
            generated = self._comp_definition(s, identities)
            if generated is None:
                continue
            identity, display_id, xml = generated
            nucleotides = self._elements(s.identity)
            self._write_fasta(identity, nucleotides)
            if identity not in self.feature_ids:
                self._insert_feature(identity, display_id, None, [], [], [], nucleotides)
            self._insert_object(identity, [s.identity], xml)

    def _comp_definition(self, sequence, identities):
        """The definition FeatureLibrary generates for an orphan sequence, made
        with pySBOL2 so its URI and triples are exactly pySBOL2's."""
        try:
            definition = sbol2.ComponentDefinition(sequence.display_id + '_comp', sbol2.BIOPAX_DNA, '1')
        except Exception:
            definition = None
        if definition is None or definition.identity in identities:
            self.logger.warning('Component could not be automatically generated for DNA sequence %s',
                                sequence.identity)
            return None
        definition.sequences = [sequence.identity]
        doc = sbol2.Document()
        doc.addComponentDefinition(definition)
        identities.add(definition.identity)
        return definition.identity, definition.displayId, doc.writeString().encode()

    def _insert_feature(self, identity, display_id, name, roles, sub_identities,
                        parent_identities, nucleotides):
        self.conn.execute(
            'INSERT INTO features VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, NULL)',
            (self.feature_count, identity, display_id, name, json.dumps(sorted(set(roles))),
             json.dumps(list(sub_identities)), json.dumps(list(parent_identities)),
             nucleotides, len(nucleotides)))
        self.feature_ids.add(identity)
        self.feature_count += 1
        self.max_length = max(self.max_length, len(nucleotides))

    def _write_fasta(self, identity, nucleotides):
        if self.fasta:
            self.fasta.write(f'>{identity}\n{nucleotides}\n')

    def _write_protein(self, definition, nucleotides):
        cds_id = f'CDS_{self.cds_counter:06d}'
        self.cds_counter += 1
        self.id_cds_map[definition.identity] = cds_id
        if self.protein_fasta:
            protein = Seq(nucleotides).translate(to_stop=True)
            description = definition.description if definition.description is not None else cds_id
            self.protein_fasta.write(f'>{cds_id} {description} \n{protein}\n')

    # Objects ----------------------------------------------------------------

    def _add_objects(self, definitions, sequences, has_children, base):
        for d in definitions.values():
            self._insert_object(d.identity, d.sequences + d.components,
                                self._fragment(d.identity, has_children, base))
        for s in sequences.values():
            self._insert_object(s.identity, [], self._fragment(s.identity, has_children, base))

    def _fragment(self, identity, has_children, base):
        """The object's own element(s) and, in a flat file, the elements of
        the children it owns, as one RDF/XML document."""
        parts = [row[0] for row in self.conn.execute(
            'SELECT xml FROM doc_elements WHERE identity = ? ORDER BY ord', (identity,))]
        if has_children:
            pending, seen = list(parts), set()
            while pending:
                element = etree.fromstring(pending.pop())
                for ref in element.xpath('.//@rdf:resource', namespaces={'rdf': RDF}):
                    if ref in seen:
                        continue
                    seen.add(ref)
                    row = self.conn.execute('SELECT xml FROM doc_children WHERE identity = ?',
                                            (ref,)).fetchone()
                    if row is not None:
                        parts.append(row[0])
                        pending.append(row[0])
        return wrap_fragment(parts, base)

    def _insert_object(self, identity, refs, xml):
        # First document wins on a duplicate identity, as in FeatureLibrary.
        cursor = self.conn.execute('INSERT OR IGNORE INTO objects VALUES (?, ?, ?)',
                                   (identity, json.dumps(refs), zlib.compress(xml)))
        self.object_count += cursor.rowcount

    # All documents ----------------------------------------------------------

    def finish(self):
        self.conn.executemany('UPDATE features SET cds_id = ? WHERE identity = ?',
                              [(cds_id, identity) for identity, cds_id in self.id_cds_map.items()])
        self.conn.executemany('INSERT INTO meta VALUES (?, ?)', [
            ('schema_version', SCHEMA_VERSION),
            ('feature_count', str(self.feature_count)),
            ('max_feature_length', str(self.max_length)),
            ('homespace', sbol2.getHomespace()),
        ])
        self.conn.executescript('DROP TABLE temp.doc_elements; DROP TABLE temp.doc_children; '
                                'DROP TABLE temp.doc_sequences;')


class PartStore:
    """A built part store. Opened read-only; safe to share between threads."""

    def __init__(self, path):
        if not os.path.exists(path):
            raise FileNotFoundError(f'Part store {path} does not exist; build it with -bi')
        self.path = path
        self._conn = sqlite3.connect(f'file:{path}?mode=ro', uri=True, check_same_thread=False)
        self._lock = threading.Lock()
        version = self._one('SELECT value FROM meta WHERE key = ?', ('schema_version',))
        if version is None or version[0] != SCHEMA_VERSION:
            raise ValueError(f'Part store {path} has schema version {version and version[0]}, '
                             f'expected {SCHEMA_VERSION}; rebuild it with -bi')

    def _one(self, sql, params=()):
        with self._lock:
            return self._conn.execute(sql, params).fetchone()

    def _all(self, sql, params=()):
        with self._lock:
            return self._conn.execute(sql, params).fetchall()

    def close(self):
        self._conn.close()

    # ------------------------------------------------------------------ build

    @classmethod
    def build(cls, sources, path, fasta_path=None, protein_fasta_path=None):
        """Write a part store for the SBOL2 RDF/XML ``sources`` (file paths, or
        bytes holding a document) to ``path``, replacing any existing file.

        The libraries are streamed with lxml, one top-level element at a
        time; no pySBOL2 Document is built. With ``fasta_path`` and
        ``protein_fasta_path``, also writes the FASTA files the aligner
        indexes and Prokka are built from, in the same pass: their records
        and CDS ids are the ones FeatureExtractor would produce, so the store
        and the indexes agree.
        """
        logger = logging.getLogger('synbict')
        tmp_path = path + '.tmp'
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        conn = sqlite3.connect(tmp_path)
        try:
            with _open_or_none(fasta_path) as fasta, _open_or_none(protein_fasta_path) as protein_fasta:
                builder = _StoreBuilder(conn, fasta, protein_fasta)
                for doc_index, source in enumerate(sources):
                    logger.info('Reading %s', source if isinstance(source, str) else f'library {doc_index}')
                    builder.add_document(source)
                builder.finish()
            conn.commit()
        finally:
            conn.close()
        os.replace(tmp_path, path)
        logger.info('Wrote part store %s (%d features, %d objects)',
                    path, builder.feature_count, builder.object_count)
        return builder

    # ------------------------------------------------------------------ read

    def meta(self, key):
        row = self._one('SELECT value FROM meta WHERE key = ?', (key,))
        return row[0] if row else None

    def feature_row(self, identity):
        return self._one('SELECT identity, nucleotides, roles, sub_identities, parent_identities '
                         'FROM features WHERE identity = ?', (identity,))

    def feature_rows(self, min_length=None, max_length=None):
        sql = ('SELECT identity, nucleotides, roles, sub_identities, parent_identities '
               'FROM features')
        clauses, params = [], []
        if min_length is not None:
            clauses.append('length >= ?')
            params.append(min_length)
        if max_length is not None:
            clauses.append('length <= ?')
            params.append(max_length)
        if clauses:
            sql += ' WHERE ' + ' AND '.join(clauses)
        return self._all(sql + ' ORDER BY ord', params)

    def object_row(self, identity):
        row = self._one('SELECT refs, fragment FROM objects WHERE identity = ?', (identity,))
        if row is None:
            return None
        return json.loads(row[0]), zlib.decompress(row[1]).decode('utf-8')

    def identities_by_name(self, name):
        """Mirror FeatureLibrary.get_definitions_by_name: an exact name match if
        there is one, otherwise names that contain or are contained in it."""
        rows = self._all('SELECT identity FROM features WHERE name = ? ORDER BY ord', (name,))
        if not rows:
            rows = self._all('SELECT identity FROM features WHERE name IS NOT NULL AND '
                             '(instr(name, ?) > 0 OR instr(?, name) > 0) ORDER BY ord', (name, name))
        return [r[0] for r in rows]

    def identity_for_cds_id(self, cds_id):
        row = self._one('SELECT identity FROM features WHERE cds_id = ?', (cds_id,))
        return row[0] if row else None


class CdsIdMap:
    """Read-only mapping from Prokka protein ids (CDS_000001) to part identities,
    with the ``in`` / ``[]`` / ``get`` interface of
    ``FeatureExtractor.cds_id_map``.

    Lookups are memoised, misses included. Prokka reports one row per CDS it
    called, so a target carrying several copies of a part asks for the same
    protein id repeatedly; without the cache each copy is another query. The
    cache holds an entry per distinct id Prokka reported, not per library part,
    so it stays proportional to the target rather than to the library.
    """

    def __init__(self, store):
        self._store = store
        self._seen = {}

    def _lookup(self, cds_id):
        try:
            return self._seen[cds_id]
        except KeyError:
            identity = self._store.identity_for_cds_id(cds_id)
            self._seen[cds_id] = identity
            return identity

    def get(self, cds_id, default=None):
        identity = self._lookup(cds_id)
        return default if identity is None else identity

    def __contains__(self, cds_id):
        return self._lookup(cds_id) is not None

    def __getitem__(self, cds_id):
        identity = self._lookup(cds_id)
        if identity is None:
            raise KeyError(cds_id)
        return identity


def _feature_from_row(row):
    identity, nucleotides, roles, sub_identities, parent_identities = row
    return Feature(nucleotides, identity, json.loads(roles),
                   json.loads(sub_identities), json.loads(parent_identities))


class StoreFeatureLibrary:
    """The read-only part of the FeatureLibrary interface, served from a PartStore.

    Holds a working Document into which the SBOL of hit parts is loaded on
    demand. That Document is this object's own, so use one instance per
    annotation run (or per request) and do not share it between threads; the
    PartStore underneath can be shared.
    """

    def __init__(self, store):
        self.store = store
        self._doc = sbol2.Document()
        self._loaded = set()
        self._features = {}
        self.cds_id_map = CdsIdMap(store)
        self.logger = logging.getLogger('synbict')

    # Feature metadata -------------------------------------------------------

    @property
    def features(self):
        """Every feature, loaded from the store. Prefer the narrower accessors
        below: this materializes the whole library's sequences."""
        return [_feature_from_row(r) for r in self.store.feature_rows()]

    def get_features_in_length_range(self, min_length, max_length):
        return [_feature_from_row(r) for r in self.store.feature_rows(min_length, max_length)]

    def max_feature_length(self):
        return int(self.store.meta('max_feature_length') or 0)

    def has_feature(self, identity):
        return self._get_feature_or_none(identity) is not None

    def get_feature(self, identity):
        feature = self._get_feature_or_none(identity)
        if feature is None:
            raise KeyError(identity)
        return feature

    def _get_feature_or_none(self, identity):
        if identity not in self._features:
            row = self.store.feature_row(identity)
            self._features[identity] = _feature_from_row(row) if row else None
        return self._features[identity]

    # SBOL objects -----------------------------------------------------------

    def get_document(self, identity):
        """The working Document, with ``identity`` and everything it references
        loaded into it. None if the store does not hold ``identity``."""
        if self._load(identity):
            return self._doc
        return None

    def get_definition(self, identity):
        doc = self.get_document(identity)
        if doc is None:
            return None
        return doc.getComponentDefinition(identity)

    def get_definitions_by_name(self, name):
        return [self.get_definition(i) for i in self.store.identities_by_name(name)]

    def _load(self, identity):
        """Load ``identity`` and its transitive references into the working
        Document. Returns False if the store does not hold ``identity``."""
        if identity in self._loaded:
            return True
        row = self.store.object_row(identity)
        if row is None:
            return False
        pending = [(identity, row)]
        while pending:
            uri, (refs, xml) = pending.pop()
            if uri in self._loaded:
                continue
            self._doc.appendString(xml)
            self._loaded.add(uri)
            for ref in refs:
                if ref not in self._loaded:
                    ref_row = self.store.object_row(ref)
                    # A reference outside the library stays dangling, exactly
                    # as it would in the full library Document.
                    if ref_row is not None:
                        pending.append((ref, ref_row))
        # appendString keeps the parsed graph; writeString rebuilds it, so it
        # is never read again.
        self._doc.graph = rdflib.Graph()
        return True

    # FeatureLibrary methods that only the extend-features path uses --------

    def update(self, require_sequence=True):
        return []

    def get_updated_documents(self):
        return []
