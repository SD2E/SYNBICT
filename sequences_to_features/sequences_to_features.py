import logging
import argparse
import os
import shutil
import sys
import tempfile
import requests
import json

from Bio.Seq import Seq
from Bio import Align
from pathlib import Path
import sbol2
from .Feature import Feature
from .FeatureLibrary import FeatureLibrary 
from .FeaturePruner import FeaturePruner
from .Annotator import SAMFeatureMapper, TableFeatureMapper, suppress_short_matches
from .FeatureAnnotatorBase import FeatureAnnotatorSimple
from .FeatureExtractor import FeatureExtractor
from .BwaAligner import BwaAligner
from .BlastAligner import BlastAligner
from .Minimap2Aligner import Minimap2Aligner
from .ProkkaAligner import ProkkaAligner
from .ProkkaParser import ProkkaParser
from .Annotator import ProkkaTableFeatureMapper
from .sbol_utils import sbol_sequence
from .ShortFeatureMatcher import ShortFeatureMatcher
from .FlashTextMatcher import get_matcher as get_flashtext_matcher
from .PartStore import PartStore, StoreFeatureLibrary

# Written by -bi next to the 'test' alignment index; read with -ps.
PART_STORE_PATH = 'test.parts.sqlite'

# import time

def load_target_file(target_file):
    logger = logging.getLogger('synbict')

    if target_file.endswith('.xml') or target_file.endswith('.sbol'):
        return load_sbol(target_file)
    elif (target_file.endswith('.gb')
            or target_file.endswith('.genbank')
            or target_file.endswith('.fasta')
            or target_file.endswith('.faa')
            or target_file.endswith('.fa')
            or target_file.endswith('.fas')
            or target_file.endswith('.fsa')):
        return load_non_sbol(target_file)
    else:
        logger.error('Extension of target file %s is unrecognized.', target_file)

        return None

# Set up the not found error for catching
try:
    # SBOLError is in the native python module
    NotFoundError = sbol2.SBOLError
except NameError:
    # The swig wrapper raises RuntimeError on not found
    NotFoundError = RuntimeError

# Set up the not unique error for catching
try:
    # SBOLError is in the native python module
    NotUniqueError = sbol2.SBOLError
except NameError:
    # The swig wrapper raises RuntimeError on not unique
    NotUniqueError = RuntimeError

def is_sbol_not_found(exc):
    return (exc.error_code() == sbol2.SBOLErrorCode.SBOL_ERROR_NOT_FOUND
        or exc.error_code() == sbol2.SBOLErrorCode.NOT_FOUND_ERROR)

def load_sbol(sbol_file):
    logger = logging.getLogger('synbict2')

    logger.info('Loading %s', sbol_file)

    doc = sbol2.Document()
    doc.read(sbol_file)

    doc.name = sbol_file

    doc.addNamespace('http://purl.org/dc/elements/1.1/', 'dc')
    doc.addNamespace('http://wiki.synbiohub.org/wiki/Terms/igem#', 'igem')
    doc.addNamespace('http://wiki.synbiohub.org/wiki/Terms/synbiohub#', 'sbh')
    doc.addNamespace('http://sbolstandard.org/gff3#', 'gff3')
    doc.addNamespace('http://cellocad.org/Terms/cello#', 'cello')

    return doc

def load_non_sbol(non_sbol_file):
    logger = logging.getLogger('synbict')

    logger.info('Loading %s', non_sbol_file)

    conversion_request = {
        'options': {
            'language' : 'SBOL2',
            'test_equality': False,
            'check_uri_compliance': False,
            'check_completeness': False,
            'check_best_practices': False,
            'fail_on_first_error': False,
            'provide_detailed_stack_trace': False,
            'subset_uri': '',
            'uri_prefix': sbol2.getHomespace(),
            'version': '1',
            'insert_type': False,
            'main_file_name': 'main file',
            'diff_file_name': 'comparison file'
        },
        'return_file': True,
        'main_file': open(non_sbol_file).read()
    }

    conversion_response = requests.post("https://validator.sbolstandard.org/validate/", json=conversion_request)

    response_dict = json.loads(conversion_response.content.decode('utf-8'))

    doc = sbol2.Document()
    doc.readString(response_dict['result'])

    doc.name = non_sbol_file

    doc.addNamespace('http://purl.org/dc/elements/1.1/', 'dc')
    doc.addNamespace('http://wiki.synbiohub.org/wiki/Terms/igem#', 'igem')
    doc.addNamespace('http://wiki.synbiohub.org/wiki/Terms/synbiohub#', 'sbh')

    return doc

def _has_min_length(feature, min_length):
    return min_length == 0 or len(feature.nucleotides) >= min_length


class FeatureCurator():

    def __init__(self, target_library, output_library=None):
        self.target_library = target_library
        self.output_library = output_library

        self.logger = logging.getLogger('synbict')

    def prune_features(self, feature_pruner, cover_offset, min_target_length, target_features=[],
            target_sub_features=[], delete_flat=False, auto_swap=False, ask_user=True):
        if self.output_library and len(self.output_library.docs) > 0:
            feature_pruner.prune(self.output_library, cover_offset, min_target_length,
                                 ask_user=ask_user, delete_flat=delete_flat, target_features=target_features,
                                 auto_swap=auto_swap, require_sequence=False)
        else:
            feature_pruner.prune(self.target_library, cover_offset, min_target_length,
                                 ask_user=ask_user, delete_flat=delete_flat, target_features=target_features,
                                 auto_swap=auto_swap)

            feature_pruner.clean(self.target_library, target_features, target_sub_features)

    def extend_features(self, feature_extender, min_target_length, extension_threshold, strip_prefixes=[]):
        feature_extender.extend_features_by_name(self.target_library,
                                                 min_target_length,
                                                 extension_threshold,
                                                 strip_prefixes)


class FeatureExtender():
    """Extends the feature library (-e) with variants of library parts derived
    from named annotations in the targets that are not linked to a part."""

    def __init__(self, feature_library, min_feature_length):
        self.feature_library = feature_library

        self.logger = logging.getLogger('synbict')

        # Lower-case sequences of the library features at least
        # min_feature_length long. An annotation whose sequence is already one
        # of these is a known part and is not turned into a variant.
        self.known_sequences = {feature.nucleotides.lower() for feature in feature_library.features
                                if feature.nucleotides and _has_min_length(feature, min_feature_length)}

    def get_updated_documents(self):
        return self.feature_library.get_updated_documents()

    def extend_features_by_name(self, target_library, min_target_length, mismatch_threshold, strip_prefixes=[]):
        self.logger.info('Extending feature library')

        aligner = Align.PairwiseAligner()
        aligner.match_score = 1
        aligner.mismatch_score = -2
        aligner.internal_gap_score = -2.5

        for target in target_library.features:
            if _has_min_length(target, min_target_length):
                target_doc = target_library.get_document(target.identity)

                target_definition = target_doc.getComponentDefinition(target.identity)

                for seq_anno in target_definition.sequenceAnnotations:
                    if (seq_anno.name and not seq_anno.component and len(seq_anno.locations) == 1
                            and seq_anno.locations[0].getTypeURI() == sbol2.SBOL_RANGE):
                        anno_start = seq_anno.locations.getRange().start
                        anno_end = seq_anno.locations.getRange().end

                        target_nucleotides = target.nucleotides[anno_start - 1:anno_end].upper()
                        rc_target_nucleotides = str(Seq(target_nucleotides).reverse_complement()).upper()

                        if (target_nucleotides.lower() not in self.known_sequences
                                and rc_target_nucleotides.lower() not in self.known_sequences):
                            feature_definitions = self.feature_library.get_definitions_by_name(seq_anno.name)

                            for feature_definition in feature_definitions:
                                if set(seq_anno.roles) == set(feature_definition.roles):
                                    feature_doc = self.feature_library.get_document(feature_definition.identity)

                                    feature_seqs = FeatureLibrary.get_DNA_sequences(feature_definition, feature_doc)

                                    if len(feature_seqs) > 0:
                                        feature_nucleotides = feature_seqs[0].elements.upper()

                                        score = aligner.score(target_nucleotides, feature_nucleotides)
                                        rc_score = aligner.score(rc_target_nucleotides, feature_nucleotides)

                                        self.logger.debug('%s score %s', seq_anno.name, str(score))
                                        self.logger.debug('%s rc score %s', seq_anno.name, str(rc_score))
                                        self.logger.debug('target nucleotides: %s', target_nucleotides)
                                        self.logger.debug('feature nucleotides: %s', feature_nucleotides)

                                        best_score = max(score, rc_score)

                                        if len(target_nucleotides) < len(feature_nucleotides):
                                            max_score = len(target_nucleotides)
                                        else:
                                            max_score = len(feature_nucleotides)

                                        if max_score - best_score < mismatch_threshold*max_score:
                                            variant_definition = FeatureLibrary.copy_component_definition(feature_definition,
                                                feature_doc, feature_doc, import_namespace=True, import_sequences=True,
                                                seq_elements=target_nucleotides, parent_definitions=[target_definition],
                                                parent_doc=target_doc, make_variant=True, strip_prefixes=strip_prefixes)

                                            if variant_definition:
                                                self.known_sequences.add(target_nucleotides.lower())

                                                self.logger.debug('Extended feature library with %s', variant_definition.identity)

        self.feature_library.update()

        self.logger.info('Finished extending feature library')


def build_indexes(sources, index_prefix='test', store_path=PART_STORE_PATH):
    """Stream the library XML ``sources`` once into the part store and the
    library FASTA files (DNA for the aligners, protein for Prokka), then build
    the BWA, BLAST and Minimap2 indexes over the DNA FASTA."""
    dna_path = index_prefix + '.fasta'
    PartStore.build(sources, store_path, dna_path, index_prefix + '_protein.fasta')
    for tool in ('bwa', 'blast', 'minimap2'):
        FeatureExtractor.build_index(dna_path, index_prefix, tool)


def normalize_circular_matches(matches, target_length):
    """Resolve alignment matches produced against a circular-extended query.

    The query for a circular target is ``seq + seq[:overlap]`` (length
    ``target_length + overlap``). A match is kept when its start lies in the
    original ``[0, target_length)`` window; matches starting at or beyond
    ``target_length`` are duplicates from the appended overlap and are dropped.
    Matches that begin before the origin and end past it keep ``end >
    target_length`` so the annotator emits a wrap-around (two-Range) annotation.
    """
    normalized = []
    for match in matches:
        start = match[1]
        if start >= target_length:
            continue
        normalized.append(match)
    return normalized

def curate(feature_library, target_library, output_library, output_files, extend_features, no_annotation,
           min_feature_length, min_target_length, extension_threshold, extension_suffix, in_place, minimal_output,
           no_pruning, deletion_roles, cover_offset, delete_flat, auto_swap, non_interactive, logger,
           complete_matches=False, strip_prefixes=[], bwa_mapping=False, minimap2_mapping=False,
           blastn_mapping=False, prokka_mapping=False, prokka_mode='exact', exact_match=False, build_index=False, feature_extender=None,
           feature_extractor=None,
           circular=False, short_feature_matching=True, nms=False, pid_threshold=95.0,
           flashtext_mapping=False):
    
    feature_curator = FeatureCurator(target_library, output_library)

    if extend_features and feature_extender is not None:
        feature_curator.extend_features(feature_extender,
                                        min_target_length,
                                        extension_threshold,
                                        strip_prefixes)

        for extended_doc in feature_extender.get_updated_documents():
            (extended_file_base, extended_file_extension) = os.path.splitext(extended_doc.name)

            if len(extension_suffix) > 0:
                extended_file = '_'.join([extended_file_base, extension_suffix]) + '.xml'
            else:
                extended_file = extended_file_base + '.xml'

            logger.info('Writing %s', extended_file)

            extended_doc.write(extended_file)

    if no_annotation:
        annotated_features = []
        annotating_features = []
    else:
        annotated_features = []
        annotating_features = []
        doc = target_library.docs[0]
        index_prefix = 'test'
        inline_matches, rc_matches = [], []

        # When short-feature matching is on, the aligner handles only
        # >=14 bp (BLASTN's significance floor; also cleanly partitions the
        # search) and the exhaustive ShortFeatureMatcher handles the
        # [min_feature_length, 13] bp range below it, so the two do not
        # overlap.
        aligner_min_length = max(min_feature_length, 14) if short_feature_matching else min_feature_length

        # ----- Circular plasmid support ---------------------------------
        # A target is treated as circular if the user passed --circular or if
        # its ComponentDefinition is already typed SO_CIRCULAR. For a circular
        # target the query is extended by appending a prefix the length of the
        # longest feature - 1, so a feature that spans the origin aligns as one
        # contiguous block. Coordinates beyond the original length are mapped
        # back in normalize_circular_matches / the annotator.
        target_seq = sbol_sequence(doc)
        target_length = len(target_seq)
        target_cd = doc.componentDefinitions[0]
        is_circular = circular or (sbol2.SO_CIRCULAR in target_cd.types)

        query_seq = None
        if is_circular:
            max_feature_length = feature_library.max_feature_length()
            overlap = max(0, min(max_feature_length - 1, target_length))
            if overlap > 0:
                query_seq = target_seq + target_seq[:overlap]
            if sbol2.SO_CIRCULAR not in target_cd.types:
                target_cd.types = target_cd.types + [sbol2.SO_CIRCULAR]
            logger.info('Annotating %s as circular (origin overlap %s bp)',
                        target_cd.displayId, overlap)

        # NMS must compare hits on the circle, not on the extended query: an
        # origin-spanning feature ends past target_length and would otherwise
        # never overlap (and so never suppress) the short parts at the 5' end,
        # even though it suppresses their equivalents at the 3' end.
        nms_target_length = target_length if (is_circular and query_seq is not None) else None

        # Every aligner call gets its own scratch directory. bwa and minimap2
        # both wrote ./aligned.sam and Prokka wrote ./PROKKA_SYNBICT, so two
        # curate() calls sharing a working directory -- a benchmark fanning out
        # over targets, or a threaded server -- raced on those paths and parsed
        # each other's output (or a half-written file).
        align_dir = tempfile.mkdtemp(prefix='synbict_align_')
        try:
            if(bwa_mapping):
                bwa = BwaAligner(index_prefix)
                output_sam_path = os.path.join(align_dir, 'aligned.sam')
                bwa.align(doc, output_sam_path, exact_match, query_seq=query_seq)
                mapper = SAMFeatureMapper(output_sam_path)
                inline_matches, rc_matches = mapper.extract_matches(exact_match=exact_match, min_feature_length=aligner_min_length,
                                                                    is_bowtie2=False, pid_threshold=pid_threshold, apply_nms=nms,
                                                                    target_length=nms_target_length)

            elif(minimap2_mapping):
                minimap2 = Minimap2Aligner(index_prefix)
                output_sam_path = os.path.join(align_dir, 'aligned.sam')
                minimap2.align(doc, output_sam_path, exact_match, query_seq=query_seq)
                mapper = SAMFeatureMapper(output_sam_path)
                inline_matches, rc_matches = mapper.extract_matches(exact_match=exact_match, min_feature_length=aligner_min_length,
                                                                    is_bowtie2=False, pid_threshold=pid_threshold, apply_nms=nms,
                                                                    target_length=nms_target_length)

            elif(blastn_mapping):
                output_sam_path = os.path.join(align_dir, 'aligned.txt')
                blast = BlastAligner(index_prefix)
                blast.align(doc, output_sam_path, exact_match, query_seq=query_seq)
                mapper = TableFeatureMapper(output_sam_path)
                inline_matches, rc_matches = mapper.extract_matches(exact_match=exact_match, min_feature_length=aligner_min_length,
                                                                     pid_threshold=pid_threshold, apply_nms=nms,
                                                                     target_length=nms_target_length)

            elif(flashtext_mapping):
                # No aligner and no index: the trie is built from the library
                # FASTA -bi wrote, the same file the three aligners index.
                # FlashText only matches exactly, so -exact and -pid do not
                # apply, and its matches cannot overlap, so neither does -nms.
                library_fasta = index_prefix + '.fasta'
                if not os.path.exists(library_fasta):
                    raise FileNotFoundError(f'{library_fasta} not found; build it with -bi')
                matcher = get_flashtext_matcher(library_fasta, aligner_min_length)
                inline_matches, rc_matches = matcher.extract_matches(
                    query_seq if query_seq is not None else target_seq)

            if prokka_mapping:
                # The protein FASTA -bi wrote alongside the DNA index: its
                # CDS_000001... headers are what cds_id_map decodes.
                protein_db = index_prefix + '_protein.fasta'
                if not os.path.exists(protein_db):
                    raise FileNotFoundError(f'{protein_db} not found; build it with -bi')
                prokka_dir = os.path.join(align_dir, 'PROKKA_SYNBICT')
                prokka = ProkkaAligner(doc, output_dir=prokka_dir, database_path=protein_db)
                prokka.align()

                outdir = Path(prokka_dir)
                pattern = "PROKKA_SYNBICT.proteins.tmp.*.blast"

                matches = sorted(outdir.glob(pattern))

                if matches:
                    blast_path = matches[-1]  # usually newest/last
                    logger.debug('Prokka protein BLAST output: %s', blast_path)

                    GFF_PATH = os.path.join(prokka_dir, 'PROKKA_SYNBICT.gff')
                    parser = ProkkaParser(GFF_PATH, blast_path)
                    final_df = parser.parse_gff_and_blast()
                    # A part-store library carries its own CDS map; otherwise it
                    # comes from the FeatureExtractor built over the library.
                    # Both answer get(), the store's by one indexed query per
                    # distinct id -- `cd in m` followed by `m[cd]` asked twice.
                    cds_id_map = getattr(feature_library, 'cds_id_map', None)
                    if cds_id_map is None:
                        cds_id_map = feature_extractor.cds_id_map
                    ids_seqs = [cds_id_map.get(cd) for cd in final_df['protein_id']]
                    final_df["ids_sequence"] = ids_seqs

                    prokkaMapper = ProkkaTableFeatureMapper()
                    prokka_inline_matches, prokka_rc_matches = prokkaMapper.extract_matches(final_df, mode=prokka_mode)
                    inline_matches = prokkaMapper.extend_list(inline_matches, prokka_inline_matches)
                    rc_matches = prokkaMapper.extend_list(rc_matches, prokka_rc_matches)
        finally:
            shutil.rmtree(align_dir, ignore_errors=True)

        # ----- Short-feature exhaustive matching (9-13 bp, always exact) --
        # Seed-based aligners cannot report matches below ~14 bp; recover the
        # [min_feature_length, 13] bp range by exact forward + reverse-
        # complement substring search and merge into the same annotation
        # pass. Always exact, regardless of exact_match / similar mode
        # (approximate matching of <14 bp motifs is not specific).
        if short_feature_matching and min_feature_length <= 13:
            short_matcher = ShortFeatureMatcher(feature_library,
                                                min_length=min_feature_length,
                                                max_length=13)
            short_query = query_seq if query_seq is not None else target_seq
            short_inline, short_rc = short_matcher.extract_matches(short_query)
            if nms:
                # The mappers already ran NMS over their own candidates, so the
                # short hits have to be suppressed here or they would sit on top
                # of the longer parts NMS just collapsed.
                short_inline, short_rc = suppress_short_matches(
                    inline_matches + rc_matches, short_inline, short_rc,
                    target_length=nms_target_length)
            inline_matches = inline_matches + short_inline
            rc_matches = rc_matches + short_rc

        if is_circular and query_seq is not None:
            # Drop matches that fall entirely inside the appended origin overlap
            # (they are duplicates of matches in the first copy). Matches that
            # straddle the origin keep end > target_length so the annotator can
            # emit a two-Range (wrap-around) SequenceAnnotation.
            inline_matches = normalize_circular_matches(inline_matches, target_length)
            rc_matches = normalize_circular_matches(rc_matches, target_length)

        simple = FeatureAnnotatorSimple(feature_library, inline_matches, rc_matches)
        # this is a different annnotate function, belong to FeatureAnnotatorSimple class
        # in_place must be threaded through, not pinned to True: annotate() derives
        # copy_definitions from it, and with in_place the matched library parts are
        # never embedded in the document that gets written -- every SequenceAnnotation
        # then points at a definition URI that is not in the file, which readers such
        # as SBOLCanvas follow to get the part's role and glyph.
        # annotate()'s fourth parameter is min_target_length, the floor on the
        # target being annotated -- not min_feature_length, the floor on the
        # library parts, which the mappers have already applied. Passing the
        # latter here left -m/--min_target_length with no effect at all.
        annotated_identities = simple.annotate(
            inline_matches, rc_matches, target_library, min_target_length,
            in_place=in_place, output_library=output_library, output_matches=False,
            complete_matches=complete_matches)

        # Which target documents came out annotated. This used to ask
        # target_library.get_non_updated_indices(), but nothing marks the target
        # library as updated any more -- FeatureAnnotatorBase stopped calling
        # update() -- so the set of non-updated indices was always every index
        # and every successful run logged that it had failed to annotate.
        # annotate() already reports the targets it annotated; ask it instead.
        annotated_indices = {target_library.get_document_index(identity)
                             for identity in annotated_identities}

        if minimal_output:
            for i in range(0, len(output_library.docs)):
                if len(output_library.docs[i].componentDefinitions) == 0:
                    logger.warning('Failed to annotate %s, possibly no constructs found with minimum length %s',
                                   target_library.docs[i].name, min_target_length)
        else:
            for i in range(0, len(target_library.docs)):
                if i not in annotated_indices:
                    logger.warning('Failed to annotate %s, possibly no constructs found with minimum length %s',
                                   target_library.docs[i].name, min_target_length)

    if not no_pruning:
        feature_pruner = FeaturePruner(feature_library, set(deletion_roles))

        feature_curator.prune_features(feature_pruner,
                                       cover_offset,
                                       min_target_length,
                                       annotated_features,
                                       annotating_features,
                                       delete_flat,
                                       auto_swap,
                                       not non_interactive)

    if not no_annotation or not no_pruning:
        if len(output_library.docs) > 0:
            for i in range(0, len(output_library.docs)):
                if sbol2.Config.getOption('validate') == True:
                    logger.info('Validating and writing %s', output_files[i])
                else:
                    logger.info('Writing %s', output_files[i])

                output_library.docs[i].write(output_files[i])
        else:
            for i in range(0, len(target_library.docs)):
                if sbol2.Config.getOption('validate') == True:
                    logger.info('Validating and writing %s', output_files[i])
                else:
                    logger.info('Writing %s', output_files[i])

                target_library.docs[i].write(output_files[i])

def download_sequences(doc, synbiohub):
    for comp_definition in doc.componentDefinitions:
        for seq_URI in comp_definition.sequences:
            download_sequence = False

            try:
                doc.getSequence(seq_URI)
            except RuntimeError:
                download_sequence = True
            except NotFoundError as exc:
                if is_sbol_not_found(exc):
                    download_sequence = True

            if download_sequence:
                try:
                    synbiohub.pull(seq_URI, doc)
                except NotFoundError as exc:
                    if is_sbol_not_found(exc):
                        logger.warning('Unable to download sequence %s, seq_URI)')
                    else:
                        raise
# run it the first time                  

def main(args=None):
    if args is None:
        args = sys.argv[1:]

    parser = argparse.ArgumentParser()

    # Common arguments
    parser.add_argument('-n', '--namespace')
    parser.add_argument('-t', '--target_files', nargs='*', default=[])
    parser.add_argument('-o', '--output_files', nargs='*', default=[])
    parser.add_argument('-s', '--output_suffix', nargs='?', default='')
    parser.add_argument('-p', '--in_place', action='store_true')
    parser.add_argument('-m', '--min_target_length', nargs='?', default=2000)
    parser.add_argument('-mo', '--minimal_output', action='store_true')
    parser.add_argument('-ni', '--non_interactive', action='store_true')
    parser.add_argument('-l', '--log_file', nargs='?', default='')
    parser.add_argument('-v', '--validate', action='store_true')

    # Sequence annotation arguments
    parser.add_argument('-f', '--feature_files', nargs='*', default=[])
    parser.add_argument('-M', '--min_feature_length', nargs='?', default=40)
    parser.add_argument('-na', '--no_annotation', action='store_true')
    parser.add_argument('-e', '--extend_features', action='store_true')
    parser.add_argument('-xs', '--extension_suffix', nargs='?', default='')
    parser.add_argument('-x', '--extension_threshold', nargs='?', default=0.05)
    parser.add_argument('-cm', '--complete_matches', action='store_true')
    parser.add_argument('-sp', '--strip_prefixes', nargs='*', default=[])

    # Annotation pruning arguments
    parser.add_argument('-c', '--cover_offset', nargs='?', default=14)
    parser.add_argument('-r', '--deletion_roles', nargs='*', default=[])
    parser.add_argument('-d', '--delete_flat', action='store_true')
    parser.add_argument('-np', '--no_pruning', action='store_true')
    parser.add_argument('-a', '--auto_swap', action='store_true')
    
    parser.add_argument('-U', '--sbh_URL', nargs='?', default=None)
    parser.add_argument('-u', '--username', nargs='?', default=None)
    parser.add_argument('-w', '--password', nargs='?', default=None)
    parser.add_argument('-F', '--feature_URLs', nargs='*', default=[])
    parser.add_argument('-T', '--target_URLs', nargs='*', default=[])
    
    # Mapping method arguments
    parser.add_argument('-bwa', '--bwa_mapping', action='store_true')
    parser.add_argument('-minimap2', '--minimap2_mapping', action='store_true')
    parser.add_argument('-blastn', '--blastn_mapping', action='store_true')
    parser.add_argument('-flashtext', '--flashtext_mapping', action='store_true',
                        help='Match with a FlashText keyword trie built from the library FASTA that -bi '
                             'wrote. Exact matches only, and matches never overlap, so a part nested '
                             'inside a longer part is not reported.')
    parser.add_argument('-prokka', '--prokka_mapping', action='store_true')
    parser.add_argument('-prokka_mode', '--prokka_mode', default='exact', choices=['exact', 'similar', 'all'])
    parser.add_argument('-exact', '--exact_mapping', action='store_true')
    parser.add_argument('-bi', '--build_index', action='store_true')
    parser.add_argument('-cir', '--circular', action='store_true',
                        help='Treat target sequences as circular plasmids so features spanning the origin are annotated')
    parser.add_argument('-nsf', '--no_short_feature_matching', action='store_true',
                        help='Disable exhaustive exact matching of short features (<14 bp) that seed-based aligners cannot report. On by default.')

    parser.add_argument('-nms', '--nms', action='store_true',
                        help='Apply non-maximum suppression to overlapping hits, keeping the highest-scoring part per locus. Applies to BWA, Minimap2 and BLASTN. OFF by default -- this flag turns it on, there is no flag to turn it off. Note that NMS also drops a part nested inside a higher-scoring one, so with a library of composite cassettes (e.g. the Cello engineered_region parts) it deletes the RBS/CDS/terminator inside the cassette; do not enable it when the constituent parts are needed, as in circuit reconstruction.')

    parser.add_argument('-pid', '--pid_threshold', nargs='?', type=float, default=95.0,
                        help='Minimum coverage-weighted DNA identity (percent, identical bases / reference length) for a hit to be kept. Applies to BWA, Minimap2 and BLASTN. Only consulted for non-exact mapping, since an exact match is 100%% by definition. Default 95.')

    parser.add_argument('-ps', '--part_store', nargs='?', default=None,
                        help='Annotate against a part store written by -bi (test.parts.sqlite) instead of parsing the '
                             'feature files. The library is then never loaded into memory: only the SBOL of the parts '
                             'the aligner hits is read from the store. Use with -bwa, -minimap2 or -blastn and the '
                             'index -bi built alongside the store; not with -e.')

    args = parser.parse_args(args)

    has_method = (args.bwa_mapping or args.minimap2_mapping or args.blastn_mapping
                  or args.prokka_mapping or args.flashtext_mapping)
    # Without a matching method curate() has nothing to annotate with: it used
    # to write the targets back unchanged and warn that no construct was long
    # enough. -bi only builds the indexes and -na skips annotation.
    if not (has_method or args.build_index or args.no_annotation):
        parser.error('choose a matching method: -bwa, -minimap2, -blastn, -flashtext or -prokka '
                     '(or -na to skip annotation, -bi to build the indexes)')

    if args.part_store:
        if args.extend_features or args.build_index:
            parser.error('-ps/--part_store cannot be combined with -e or -bi')
        if not has_method:
            parser.error('-ps/--part_store needs an aligner: -bwa, -minimap2, -blastn, -flashtext or -prokka')

    logger = logging.getLogger('synbict')
    logger.setLevel(logging.DEBUG)
    logger.propagate = False

    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)

    formatter = logging.Formatter('%(asctime)s ; %(levelname)s ; %(message)s')

    console_handler.setFormatter(formatter)

    logger.addHandler(console_handler)

    if len(args.log_file) > 0:
        file_handler = logging.FileHandler(args.log_file, "w")
        file_handler.setLevel(logging.DEBUG)

        file_handler.setFormatter(formatter)

        logger.addHandler(file_handler)

    sbol2.setHomespace(args.namespace)
    sbol2.Config.setOption('validate', args.validate)
    sbol2.Config.setOption('sbol_typed_uris', False)
    sbol2.Config.setOption('sbol_compliant_uris', True)

    sbh_arg_types = []

    if args.username:
        sbh_arg_types.append('username')

    if args.password:
        sbh_arg_types.append('password')

    if args.sbh_URL:
        synbiohub = sbol2.PartShop(args.sbh_URL)

        if len(sbh_arg_types) == 2:
            try:
                synbiohub.login(args.username, args.password)
            except SBOLError as exc:
                if exc.error_code() == sbol2.SBOLErrorCode.SBOL_ERROR_BAD_HTTP_REQUEST:
                    logger.warning('Unable to log into SynBioHub instance with URL %s', args.sbh_URL)
        elif len(sbh_arg_types) == 1:
            logger.warning('SynBioHub %s was provided but %s is missing.',
                           sbh_arg_types[0],
                           {'username', 'password'}.difference(sbh_arg_types).pop())

    else:
        synbiohub = None

        if len(sbh_arg_types) > 0:
            logger.warning('SynBioHub %s were provided but a SynBioHub instance URL is missing.',
                           ', '.join(sbh_arg_types))

    target_files = []

    for target_file in args.target_files:
        if os.path.isdir(target_file):
            target_files.extend([os.path.join(target_file, tf) for tf in os.listdir(target_file) if
                                 os.path.isfile(os.path.join(target_file, tf)) and (tf.endswith('.xml') or
                                                                                    tf.endswith('.sbol') or
                                                                                    tf.endswith('.gb') or
                                                                                    tf.endswith('.genbank') or
                                                                                    tf.endswith('.fasta') or
                                                                                    tf.endswith('.faa') or
                                                                                    tf.endswith('.fa') or
                                                                                    tf.endswith('.fas') or
                                                                                    tf.endswith('.fsa'))])
        else:
            target_files.append(target_file)

    output_files = []

    for i in range(0, len(target_files)):
        if len(args.output_files) == 1 and os.path.isdir(args.output_files[0]):
            (target_file_path, target_filename) = os.path.split(target_files[i])
            (target_file_base, target_file_extension) = os.path.splitext(target_filename)

            if len(args.output_suffix) > 0:
                output_files.append(os.path.join(args.output_files[0], '_'.join([target_file_base, args.output_suffix + '.xml'])))
            else:
                output_files.append(os.path.join(args.output_files[0], target_file_base + '.xml'))
        elif i < len(args.output_files):
            output_files.append(args.output_files[i])
        else:
            (target_file_base, target_file_extension) = os.path.splitext(target_files[i])

            if len(args.output_suffix) > 0:
                output_files.append('_'.join([target_file_base, args.output_suffix + '.xml']))
            else:
                output_files.append(target_file_base + '.xml')

    for i in range(0, len(args.target_URLs)):
        if i + len(target_files) < len(args.output_files):
            output_files.append(args.output_files[i])
        else:
            output_files.append('_'.join(['output', str(i + len(target_files))]) + '.xml')

    feature_docs = []

    # -bi streams the feature files itself; -ps does not read them at all.
    for feature_file in ([] if (args.part_store or args.build_index) else args.feature_files):
        feature_docs.append(load_sbol(feature_file))

    if synbiohub and not args.part_store:
        for feature_URL in args.feature_URLs:
            feature_doc = sbol2.Document()

            try:
                synbiohub.pull(feature_URL, feature_doc)

                download_sequences(feature_doc, synbiohub)

                feature_docs.append(feature_doc)
            except NotFoundError as exc:
                if is_sbol_not_found(exc):
                    logger.warning('Unable to find feature URL %s at %s', feature_URL, sbh_URL)
                else:
                    raise

    if args.build_index:
        feature_library = feature_extender = feature_extractor = None
    elif args.part_store:
        if args.feature_files or args.feature_URLs:
            logger.info('Using part store %s; the feature files are not loaded', args.part_store)
        feature_library = StoreFeatureLibrary(PartStore(args.part_store))
        feature_extender = None
        feature_extractor = None
    else:
        feature_library = FeatureLibrary(feature_docs)
        feature_extender = FeatureExtender(feature_library, int(args.min_feature_length)) if args.extend_features else None
        # Only Prokka (CDS id -> part) reads the extractor, and it holds a
        # second copy of every library sequence plus its translation. Built
        # after FeatureLibrary, which adds definitions for orphan sequences.
        feature_extractor = FeatureExtractor(feature_docs) if args.prokka_mapping else None
    # build index for blastn, bwa, minimap2, this is pre-calculated for fast mode
    if args.build_index: 
        if args.extend_features or not args.no_annotation:
            # Libraries pulled from SynBioHub are already Documents; hand
            # their XML to the same streaming reader as the files.
            build_indexes(list(args.feature_files) + [doc.writeString().encode() for doc in feature_docs])
            logger.info('Finished building indexes')
    else:
        if args.extend_features:
            target_docs = []

            for target_file in target_files:
                target_docs.append(load_target_file(target_file))

            if synbiohub:
                for target_URL in args.target_URLs:
                    target_doc = sbol2.Document()

                    try:
                        synbiohub.pull(target_URL, target_doc)

                        download_sequences(target_doc, synbiohub)

                        target_docs.append(target_doc)
                    except NotFoundError as exc:
                        target_docs.append(None)

                        if is_sbol_not_found(exc):
                            logger.warning('Unable to find target URL %s at %s', target_URL, sbh_URL)
                        else:
                            raise

            filtered_output_files = [output_files[i] for i in range(0, len(target_docs)) if target_docs[i]]

            target_docs = [target_docs[i] for i in range(0, len(target_docs)) if target_docs[i]]

            target_library = FeatureLibrary(target_docs, False)

            if args.minimal_output:
                output_docs = [sbol2.Document() for i in range(0, len(target_library.docs))]
            else:
                output_docs = []

            output_library = FeatureLibrary(output_docs, False)

            curate(feature_library, target_library, output_library, filtered_output_files, args.extend_features,
                args.no_annotation, int(args.min_feature_length), int(args.min_target_length),
                float(args.extension_threshold), args.extension_suffix, args.in_place, args.minimal_output,
                args.no_pruning, args.deletion_roles, int(args.cover_offset), args.delete_flat, args.auto_swap,
                args.non_interactive, logger, args.complete_matches, args.strip_prefixes,
                args.bwa_mapping, args.minimap2_mapping, args.blastn_mapping, args.prokka_mapping, args.prokka_mode, args.exact_mapping, args.build_index, feature_extender, feature_extractor, circular=args.circular, short_feature_matching=not args.no_short_feature_matching, nms=args.nms, pid_threshold=args.pid_threshold, flashtext_mapping=args.flashtext_mapping)
        else:
            for i in range(0, len(target_files)):
                target_doc = load_target_file(target_files[i])

                if target_doc:
                    target_library = FeatureLibrary([target_doc], False)

                    if args.minimal_output:
                        output_docs = [sbol2.Document()]
                    else:
                        output_docs = []

                    output_library = FeatureLibrary(output_docs, False)

                    curate(feature_library, target_library, output_library, [output_files[i]], args.extend_features,
                        args.no_annotation, int(args.min_feature_length), int(args.min_target_length),
                        float(args.extension_threshold), args.extension_suffix, args.in_place, args.minimal_output,
                        args.no_pruning, args.deletion_roles, int(args.cover_offset), args.delete_flat, args.auto_swap,
                        args.non_interactive, logger, args.complete_matches, args.strip_prefixes,
                        args.bwa_mapping, args.minimap2_mapping, args.blastn_mapping, args.prokka_mapping, args.prokka_mode, args.exact_mapping, args.build_index, feature_extender, feature_extractor, circular=args.circular, short_feature_matching=not args.no_short_feature_matching, nms=args.nms, pid_threshold=args.pid_threshold, flashtext_mapping=args.flashtext_mapping)

            if synbiohub:
                for target_URL in args.target_URLs:
                    try:
                        target_doc = sbol2.Document()

                        synbiohub.pull(target_URL, target_doc)

                        download_sequences(target_doc, synbiohub)
                    except NotFoundError as exc:
                        if is_sbol_not_found(exc):
                            logger.warning('Unable to find target URL %s at %s', target_URL, sbh_URL)
                        else:
                            raise

                        target_doc = None

                    if target_doc:
                        target_library = FeatureLibrary([target_doc], False)

                        if args.minimal_output:
                            output_docs = [sbol2.Document()]
                        else:
                            output_docs = []

                        output_library = FeatureLibrary(output_docs, False)

                        curate(feature_library, target_library, output_library, [output_files[i]], args.extend_features,
                            args.no_annotation, int(args.min_feature_length), int(args.min_target_length),
                            float(args.extension_threshold), args.extension_suffix, args.in_place, args.minimal_output,
                            args.no_pruning, args.deletion_roles, int(args.cover_offset), args.delete_flat, args.auto_swap,
                            args.non_interactive, logger, args.complete_matches, args.strip_prefixes,
                            args.bwa_mapping, args.minimap2_mapping, args.blastn_mapping, args.prokka_mapping, args.prokka_mode, args.exact_mapping, args.build_index, feature_extender, feature_extractor, circular=args.circular, short_feature_matching=not args.no_short_feature_matching, nms=args.nms, pid_threshold=args.pid_threshold, flashtext_mapping=args.flashtext_mapping)

        logger.info('Finished curating')

if __name__ == '__main__':
    main()
