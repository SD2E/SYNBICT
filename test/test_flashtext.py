import os
import random
import tempfile
import unittest

from sequences_to_features.FlashTextMatcher import (
    FlashTextMatcher, get_matcher, read_fasta, reverse_complement)


def random_dna(rng, length):
    return ''.join(rng.choice('ACGT') for _ in range(length))


class FlashTextMatcherTests(unittest.TestCase):

    # A 400 bp target carrying four library parts:
    #   long    [50, 150)   forward
    #   nested  [80, 110)   forward, inside long
    #   twin              the same sequence as long, under a second identity
    #   reverse [200, 260)  on the reverse strand
    #   short   [300, 320)  forward, 20 bp
    # and one part that is not in the target at all.
    @classmethod
    def setUpClass(cls):
        rng = random.Random(20261217)
        cls.target = random_dna(rng, 400)
        cls.parts = {
            'long': cls.target[50:150],
            'nested': cls.target[80:110],
            'twin': cls.target[50:150],
            'reverse': reverse_complement(cls.target[200:260]),
            'short': cls.target[300:320],
            'absent': random_dna(rng, 60),
        }
        handle, cls.fasta = tempfile.mkstemp(suffix='.fasta')
        with os.fdopen(handle, 'w') as fasta:
            for identity, sequence in cls.parts.items():
                fasta.write(f'>{identity}\n{sequence}\n')

    @classmethod
    def tearDownClass(cls):
        os.remove(cls.fasta)

    @staticmethod
    def found(matches):
        return sorted((sorted(f.identity for f in features), start, end)
                      for features, start, end in matches)

    def test_read_fasta(self):
        self.assertEqual(dict(read_fasta(self.fasta)), self.parts)

    def test_forward_and_reverse_matches(self):
        inline, rc = FlashTextMatcher(self.fasta, 20).extract_matches(self.target)

        # Parts with one sequence are reported together, and the part nested
        # inside a longer one is not reported: FlashText matches never overlap.
        self.assertEqual(self.found(inline), [(['long', 'twin'], 50, 150),
                                              (['short'], 300, 320)])
        # Reverse-strand matches come back in forward-strand coordinates.
        self.assertEqual(self.found(rc), [(['reverse'], 200, 260)])

    def test_matching_ignores_case(self):
        inline, rc = FlashTextMatcher(self.fasta, 20).extract_matches(self.target.lower())

        self.assertEqual(len(inline), 2)
        self.assertEqual(len(rc), 1)

    def test_min_feature_length(self):
        matcher = FlashTextMatcher(self.fasta, 40)
        inline, rc = matcher.extract_matches(self.target)

        # 'short' (20 bp) and 'nested' (30 bp) are left out of the trie.
        self.assertEqual(matcher.keyword_count, 3)
        self.assertEqual(self.found(inline), [(['long', 'twin'], 50, 150)])

        # The floor can be raised for one call, not lowered.
        inline, rc = matcher.extract_matches(self.target, min_feature_length=80)
        self.assertEqual(self.found(inline), [(['long', 'twin'], 50, 150)])
        self.assertEqual(rc, [])

    def test_nested_part_is_found_without_its_parent(self):
        handle, fasta = tempfile.mkstemp(suffix='.fasta')
        with os.fdopen(handle, 'w') as out:
            out.write(f">nested\n{self.parts['nested']}\n")
        try:
            inline, rc = FlashTextMatcher(fasta, 20).extract_matches(self.target)
        finally:
            os.remove(fasta)

        self.assertEqual(self.found(inline), [(['nested'], 80, 110)])

    def test_palindrome_is_reported_once(self):
        half = 'ACGGTCAGCTTAGGCATCGA'
        palindrome = half + reverse_complement(half)
        target = 'T' * 30 + palindrome + 'T' * 30
        handle, fasta = tempfile.mkstemp(suffix='.fasta')
        with os.fdopen(handle, 'w') as out:
            out.write(f'>palindrome\n{palindrome}\n')
        try:
            inline, rc = FlashTextMatcher(fasta, 20).extract_matches(target)
        finally:
            os.remove(fasta)

        self.assertEqual(self.found(inline), [(['palindrome'], 30, 70)])
        self.assertEqual(rc, [])

    def test_matcher_is_built_once_per_library(self):
        self.assertIs(get_matcher(self.fasta, 40), get_matcher(self.fasta, 40))
        self.assertIsNot(get_matcher(self.fasta, 40), get_matcher(self.fasta, 20))


if __name__ == '__main__':
    unittest.main()
