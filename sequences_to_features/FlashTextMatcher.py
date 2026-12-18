"""Exact matching with a FlashText keyword trie.

FlashText is the matcher SYNBICT 1 was built on. It is kept here as one more
way to find matches, over the same inputs as the aligners: the trie is built
from the library FASTA that ``-bi`` writes (the file BWA, BLAST and Minimap2
index), and the matches go to the same FeatureAnnotatorSimple pass, which
reads the matched parts from the part store. The library itself is never
loaded.

FlashText has no index file. The trie is built when a run starts and held in
memory, at a cost of a few hundred bytes per library base.

Two properties of FlashText carry over from SYNBICT 1 and set what it can
find:

* It matches whole words, so every base is made a word of its own by joining
  the bases with spaces, on both the library and the target side.
* It reports the longest keyword at each position and then resumes after it,
  so matches never overlap. A part nested inside a longer part, or overlapping
  the end of one, is not reported.

The output format -- (feature_list, start, end) tuples split into inline and
reverse-complement matches, with 0-based, half-open coordinates on the forward
strand of the query -- is that of TableFeatureMapper and SAMFeatureMapper.
"""
import os

from flashtext import KeywordProcessor

from .Feature import Feature

_COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def reverse_complement(sequence):
    return sequence.translate(_COMPLEMENT)[::-1]


def read_fasta(fasta_path):
    """Yield (identity, sequence) from the library FASTA."""
    identity = None
    chunks = []
    with open(fasta_path) as fasta:
        for line in fasta:
            line = line.strip()
            if line.startswith('>'):
                if identity is not None:
                    yield identity, ''.join(chunks)
                identity = line[1:].split()[0] if len(line) > 1 else None
                chunks = []
            elif line:
                chunks.append(line)
    if identity is not None:
        yield identity, ''.join(chunks)


class FlashTextMatcher:
    """A FlashText trie over the library parts of at least ``min_feature_length``.

    Parts with the same sequence share one keyword, so a match annotates every
    one of them, as the aligners do when they report each identical part.
    """

    def __init__(self, fasta_path, min_feature_length=40):
        self.fasta_path = fasta_path
        self.min_feature_length = min_feature_length
        self.feature_matcher = KeywordProcessor()
        self.keyword_count = 0
        self.inline_matches = []
        self.rc_matches = []

        for identity, sequence in read_fasta(fasta_path):
            if len(sequence) < max(min_feature_length, 1):
                continue
            keyword = ' '.join(sequence)
            if keyword in self.feature_matcher:
                identities = self.feature_matcher.get_keyword(keyword)
                if identity not in identities:
                    identities.append(identity)
            else:
                self.feature_matcher.add_keyword(keyword, [identity])
                self.keyword_count += 1

    def _find(self, sequence):
        """(identities, start, end) for every keyword found in ``sequence``."""
        found = self.feature_matcher.extract_keywords(' '.join(sequence), span_info=True)
        # Base i sits at character 2i of the spaced text, and a match ends on
        # the character after its last base.
        return [(identities, start // 2, (end + 1) // 2) for identities, start, end in found]

    def extract_matches(self, target_nucleotides, min_feature_length=None):
        """Return (inline_matches, rc_matches) for the target sequence.

        ``min_feature_length`` can raise the floor the trie was built with; it
        is here so the call matches the aligner mappers'.
        """
        floor = self.min_feature_length if min_feature_length is None \
            else max(self.min_feature_length, min_feature_length)
        sequence = str(target_nucleotides)
        length = len(sequence)
        self.inline_matches = []
        self.rc_matches = []

        for identities, start, end in self._find(sequence):
            if end - start >= floor:
                self.inline_matches.append((self._features(identities), start, end))

        for identities, start, end in self._find(reverse_complement(sequence)):
            if end - start < floor:
                continue
            # Back to forward-strand coordinates. A part that reads the same on
            # both strands was already reported as an inline match there.
            match = (length - end, length - start)
            if any((m[1], m[2]) == match and set(f.identity for f in m[0]) == set(identities)
                   for m in self.inline_matches):
                continue
            self.rc_matches.append((self._features(identities), match[0], match[1]))

        return self.inline_matches, self.rc_matches

    @staticmethod
    def _features(identities):
        return [Feature(nucleotides='', identity=identity, roles='') for identity in identities]


_MATCHERS = {}


def get_matcher(fasta_path, min_feature_length):
    """The matcher for this FASTA, built once per process.

    curate() runs once per target; without this a run over many targets would
    rebuild the trie for each of them.
    """
    stat = os.stat(fasta_path)
    key = (os.path.abspath(fasta_path), stat.st_mtime_ns, stat.st_size, min_feature_length)
    if key not in _MATCHERS:
        _MATCHERS.clear()
        _MATCHERS[key] = FlashTextMatcher(fasta_path, min_feature_length)
    return _MATCHERS[key]
