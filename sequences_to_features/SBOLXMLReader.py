"""Stream the top-level objects of an SBOL2 RDF/XML file with lxml.

Building a part store does not need pySBOL2 objects: it needs, per
ComponentDefinition and Sequence, a handful of fields (identity, types, roles,
sequence links, sub-part links, elements) and the object's own XML to store
as its fragment. Parsing the whole library into pySBOL2 costs ~18x the XML in
memory; reading it element by element here keeps only the current top-level
element in memory.

Handled layouts:

* nested (what pySBOL2, libSBOLj and SynBioHub write): each top-level object
  is one element directly under rdf:RDF, its owned children inline;
* flat (what a generic RDF/XML serializer writes): owned children are
  separate elements under rdf:RDF, referenced with rdf:resource. They are
  yielded too, typed, so the caller can gather them into their owner's
  fragment.

Not handled: one object described across several sibling elements (the extra
elements are ignored unless they carry the object's type), rdf:parseType
Resource/Collection inside the fields read here.
"""
from urllib.parse import urljoin

from lxml import etree

RDF = 'http://www.w3.org/1999/02/22-rdf-syntax-ns#'
SBOL = 'http://sbols.org/v2#'
DCTERMS = 'http://purl.org/dc/terms/'
PROV = 'http://www.w3.org/ns/prov#'
OM = 'http://www.ontology-of-units-of-measure.org/resource/om-2/'
XML_BASE = '{http://www.w3.org/XML/1998/namespace}base'

COMPONENT_DEFINITION = SBOL + 'ComponentDefinition'
SEQUENCE = SBOL + 'Sequence'
COMPONENT = SBOL + 'Component'

# Classes of the objects SBOL2 top levels own (never top levels themselves).
OWNED_TYPES = {SBOL + name for name in (
    'Component', 'SequenceAnnotation', 'SequenceConstraint', 'Range', 'Cut',
    'GenericLocation', 'MapsTo', 'FunctionalComponent', 'Module', 'Interaction',
    'Participation', 'VariableComponent', 'Usage', 'Association')} | {OM + 'Measure'}

_ABOUT = f'{{{RDF}}}about'
_ID = f'{{{RDF}}}ID'
_NODE_ID = f'{{{RDF}}}nodeID'
_RESOURCE = f'{{{RDF}}}resource'
_DESCRIPTION = f'{{{RDF}}}Description'
_TYPE = f'{{{RDF}}}type'


def _clark_to_uri(tag):
    """'{ns}local' -> 'nslocal'."""
    return tag[1:].replace('}', '', 1) if tag.startswith('{') else tag


class XMLObject:
    """One top-level element of an RDF/XML file. Valid only until the
    iterator that produced it advances; copy out what you need."""

    def __init__(self, element, identity, types, base):
        self.element = element
        self.identity = identity
        self.types = types
        self._base = base

    def _resolve(self, uri):
        return urljoin(self._base, uri) if self._base else uri

    def literal(self, prop):
        """The first value of a literal property (child text or property
        attribute), or None."""
        child = self.element.find(prop)
        if child is not None:
            return child.text or ''
        return self.element.get(prop)

    def resources(self, prop):
        """The rdf:resource values of a property, in document order."""
        return [self._resolve(c.get(_RESOURCE)) for c in self.element.iterchildren(prop)
                if c.get(_RESOURCE) is not None]

    def components(self):
        """Sub-components as (definition, None) when inline, or
        (None, component URI) when the Component is a separate element."""
        out = []
        for prop in self.element.iterchildren(f'{{{SBOL}}}component'):
            ref = prop.get(_RESOURCE)
            if ref is not None:
                out.append((None, self._resolve(ref)))
                continue
            for component in prop:
                definition = component.find(f'{{{SBOL}}}definition')
                if definition is not None and definition.get(_RESOURCE) is not None:
                    out.append((self._resolve(definition.get(_RESOURCE)), None))
        return out

    def all_resources(self):
        """Every rdf:resource in the element's subtree."""
        return [self._resolve(r) for r in self.element.xpath('.//@rdf:resource', namespaces={'rdf': RDF})]

    def xml(self):
        return etree.tostring(self.element, with_tail=False)


def wrap_fragment(xml_parts, base=None):
    """Wrap serialized top-level elements in an rdf:RDF document."""
    base_attr = f' xml:base="{base}"' if base else ''
    head = f'<?xml version="1.0" encoding="utf-8"?>\n<rdf:RDF xmlns:rdf="{RDF}"{base_attr}>\n'
    return head.encode() + b'\n'.join(xml_parts) + b'\n</rdf:RDF>\n'


class SBOLXMLReader:
    """Iterate over the top-level elements of one RDF/XML source (a path, a
    file object, or bytes/str holding the document)."""

    def __init__(self, source):
        if isinstance(source, str) and source.lstrip().startswith('<'):
            source = source.encode()
        if isinstance(source, bytes):
            import io
            source = io.BytesIO(source)
        self.source = source
        self.base = None

    def __iter__(self):
        depth = 0
        root = None
        for event, element in etree.iterparse(self.source, events=('start', 'end'),
                                              huge_tree=True, remove_comments=True):
            if event == 'start':
                if depth == 0:
                    root = element
                    self.base = element.get(XML_BASE)
                depth += 1
                continue
            depth -= 1
            if depth != 1:
                continue
            obj = self._object(element)
            if obj is not None:
                yield obj
            # Free the element and its already processed siblings.
            element.clear()
            while element.getprevious() is not None:
                del root[0]

    def _object(self, element):
        if not isinstance(element.tag, str):
            return None   # processing instruction
        identity = element.get(_ABOUT)
        if identity is not None:
            identity = urljoin(self.base, identity) if self.base else identity
        elif element.get(_ID) is not None:
            identity = (self.base or '') + '#' + element.get(_ID)
        elif element.get(_NODE_ID) is not None:
            identity = '_:' + element.get(_NODE_ID)
        else:
            return None
        types = set()
        if element.tag != _DESCRIPTION:
            types.add(_clark_to_uri(element.tag))
        for type_element in element.iterchildren(_TYPE):
            if type_element.get(_RESOURCE) is not None:
                types.add(type_element.get(_RESOURCE))
        return XMLObject(element, identity, types, self.base)
