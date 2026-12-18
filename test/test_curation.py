import os
import shutil
import tempfile
import unittest

import sbol2

from sequences_to_features import FeatureLibrary
from sequences_to_features import FeaturePruner
from sequences_to_features import load_sbol
from sequences_to_features.sequences_to_features import build_indexes, PART_STORE_PATH
from sequences_to_features.PartStore import PartStore, StoreFeatureLibrary
from sequences_to_features.BlastAligner import BlastAligner
from sequences_to_features.Annotator import TableFeatureMapper
from sequences_to_features.FlashTextMatcher import FlashTextMatcher
from sequences_to_features.sbol_utils import sbol_sequence
from sequences_to_features.FeatureAnnotatorBase import FeatureAnnotatorSimple
from features_to_circuits import CircuitLibrary
from features_to_circuits import CircuitBuilder

HERE = os.path.dirname(os.path.realpath(__file__))
CELLO_LIBRARY = os.path.join(HERE, 'cello_library.xml')
SIMPLE_DEVICE = os.path.join(HERE, 'simple_device.xml')
GENETIC_NAND = os.path.join(HERE, 'genetic_nand.xml')

HOMESPACE = 'http://synbict.org'
CELLO = 'https://synbiohub.programmingbiology.org/public/Cello_Parts/'
MIN_FEATURE_LENGTH = 40

# build_indexes() indexes the library for all three aligners, so all three
# have to be installed even though the tests only align with BLASTN.
ALIGNERS = ('blastn', 'makeblastdb', 'bwa', 'minimap2')
MISSING = [tool for tool in ALIGNERS if shutil.which(tool) is None]


@unittest.skipIf(MISSING, 'not on PATH: ' + ', '.join(MISSING))
class CurationTests(unittest.TestCase):

    # The aligners find their index by the prefix 'test' relative to the
    # working directory, so the suite builds it once in a scratch directory
    # and runs from there.
    @classmethod
    def setUpClass(cls):
        sbol2.setHomespace(HOMESPACE)
        sbol2.Config.setOption('validate', False)
        sbol2.Config.setOption('sbol_typed_uris', False)

        cls.start_dir = os.getcwd()
        cls.work_dir = tempfile.mkdtemp(prefix='synbict_test_')
        os.chdir(cls.work_dir)
        build_indexes([CELLO_LIBRARY])

    @classmethod
    def tearDownClass(cls):
        os.chdir(cls.start_dir)
        shutil.rmtree(cls.work_dir, ignore_errors=True)

    # The two ways of holding the part library: read from the on-disk part
    # store as parts are hit, or parsed whole into pySBOL2. Every test runs
    # against both and expects the same answer.
    def feature_libraries(self):
        yield 'part store', StoreFeatureLibrary(PartStore(PART_STORE_PATH))
        yield 'in memory', FeatureLibrary([load_sbol(CELLO_LIBRARY)])

    # BLASTN exact matching followed by annotation, as curate() runs it.
    def annotate(self, feature_library, target_doc, target_library, min_target_length,
                 in_place=False):
        alignment = os.path.join(self.work_dir, 'aligned.txt')
        BlastAligner('test').align(target_doc, alignment, True)
        inline_matches, rc_matches = TableFeatureMapper(alignment).extract_matches(
            exact_match=True, min_feature_length=MIN_FEATURE_LENGTH)

        annotator = FeatureAnnotatorSimple(feature_library, inline_matches, rc_matches)
        return annotator.annotate(inline_matches, rc_matches, target_library,
                                  min_target_length, in_place=in_place)

    def annotate_and_prune(self, feature_library, **prune_options):
        min_target_length = 800

        target_doc = load_sbol(SIMPLE_DEVICE)
        target_library = FeatureLibrary([target_doc], True)

        annotated_identities = self.annotate(feature_library, target_doc, target_library,
                                             min_target_length)
        added_features = target_library.update()

        feature_pruner = FeaturePruner(feature_library)
        feature_pruner.prune(target_library, 14, min_target_length, False,
                             FeatureLibrary([], False), **prune_options)

        annotated_features = [f for f in added_features if f.identity in annotated_identities]
        annotating_features = [f for f in added_features if f.identity not in annotated_identities]
        feature_pruner.clean(target_library, annotated_features, annotating_features)

        return target_doc

    # The device carries three flat annotations (promoter, CDS, terminator).
    # Annotation adds the two library parts found in it, each linked to its
    # library definition, and embeds those definitions in the document.
    def test_annotation(self):
        for name, feature_library in self.feature_libraries():
            with self.subTest(library=name):
                target_doc = load_sbol(SIMPLE_DEVICE)
                target_library = FeatureLibrary([target_doc], True)
                target = target_doc.componentDefinitions[0]

                annotated_identities = self.annotate(feature_library, target_doc,
                                                     target_library, 800)

                self.assertEqual(annotated_identities, [target.identity])

                found = {}
                for anno in target.sequenceAnnotations:
                    if anno.component:
                        definition = target.components.get(anno.component).definition
                        location = anno.locations[0]
                        found[definition] = (location.start, location.end)

                self.assertEqual(found, {CELLO + 'pBAD/1': (1, 331),
                                         CELLO + 'L3S3P11/1': (1418, 1464)})
                self.assertEqual(len(target.sequenceAnnotations), 5,
                    "Annotated ComponentDefinition should keep its three flat SequenceAnnotations and gain two for pBAD and L3S3P11.")
                self.assertEqual(len(target_doc.componentDefinitions), 3,
                    "Annotated document should contain the target plus the definitions of pBAD and L3S3P11.")
                self.assertEqual(len(target_doc.sequences), 3,
                    "Annotated document should contain the target's Sequence plus those of pBAD and L3S3P11.")

    # FlashText reads the library FASTA build_indexes() wrote and feeds the same
    # annotator. Neither part in this device overlaps another, so it finds what
    # BLASTN finds.
    def test_annotation_with_flashtext(self):
        for name, feature_library in self.feature_libraries():
            with self.subTest(library=name):
                target_doc = load_sbol(SIMPLE_DEVICE)
                target_library = FeatureLibrary([target_doc], True)
                target = target_doc.componentDefinitions[0]

                matcher = FlashTextMatcher('test.fasta', MIN_FEATURE_LENGTH)
                inline_matches, rc_matches = matcher.extract_matches(sbol_sequence(target_doc))
                annotator = FeatureAnnotatorSimple(feature_library, inline_matches, rc_matches)
                annotated_identities = annotator.annotate(inline_matches, rc_matches,
                                                          target_library, 800)

                self.assertEqual(annotated_identities, [target.identity])

                found = {}
                for anno in target.sequenceAnnotations:
                    if anno.component:
                        definition = target.components.get(anno.component).definition
                        location = anno.locations[0]
                        found[definition] = (location.start, location.end)

                self.assertEqual(found, {CELLO + 'pBAD/1': (1, 331),
                                         CELLO + 'L3S3P11/1': (1418, 1464)})

    # With in_place the library definitions are not copied into the document.
    def test_annotation_in_place(self):
        for name, feature_library in self.feature_libraries():
            with self.subTest(library=name):
                target_doc = load_sbol(SIMPLE_DEVICE)
                target_library = FeatureLibrary([target_doc], True)

                self.annotate(feature_library, target_doc, target_library, 800, in_place=True)

                self.assertEqual(len(target_doc.componentDefinitions[0].sequenceAnnotations), 5)
                self.assertEqual(len(target_doc.componentDefinitions), 1,
                    "In-place annotation should not add the definitions of pBAD or L3S3P11.")
                self.assertEqual(len(target_doc.sequences), 1,
                    "In-place annotation should not add the Sequences of pBAD or L3S3P11.")

    # Remove all overlapping features from the target construct, flat ones included.
    def test_pruning_overlapping(self):
        for name, feature_library in self.feature_libraries():
            with self.subTest(library=name):
                target_doc = self.annotate_and_prune(feature_library, keep_flat=False)
                pruned_definition = target_doc.componentDefinitions[0]

                self.assertEqual(len(target_doc.componentDefinitions), 1,
                    "Cleaned document does not contain exactly one ComponentDefinition. Should contain one for UnnamedPart and none for pBAD or L3S3P11.")
                self.assertEqual(len(target_doc.sequences), 1,
                    "Cleaned document does not contain exactly one Sequence. Should contain one for UnnamedPart and none for pBAD or L3S3P11.")
                self.assertEqual([anno.name for anno in pruned_definition.sequenceAnnotations], ['CDS'],
                    "Pruned ComponentDefinition does not contain exactly one SequenceAnnotation. Should contain one for CDS and none for pBAD, L3S3P11, promoter, or terminator.")
                self.assertEqual(len(pruned_definition.components), 0,
                    "Pruned ComponentDefinition does not contain exactly zero Components. Should contain none for pBAD or L3S3P11.")

    # Remove the pBAD and L3S3P11 annotations, which coincide with the flat
    # promoter and terminator annotations the construct already had. That
    # leaves the construct as it started, and pBAD and L3S3P11 are removed
    # from the document since they are no longer sub-parts of any construct.
    def test_pruning_annotated(self):
        for name, feature_library in self.feature_libraries():
            with self.subTest(library=name):
                target_doc = self.annotate_and_prune(feature_library)
                pruned_definition = target_doc.componentDefinitions[0]

                self.assertEqual(len(target_doc.componentDefinitions), 1,
                    "Cleaned document does not contain exactly one ComponentDefinition. Should contain one for UnnamedPart and none for pBAD or L3S3P11.")
                self.assertEqual(len(target_doc.sequences), 1,
                    "Cleaned document does not contain exactly one Sequence. Should contain one for UnnamedPart and none for pBAD or L3S3P11.")
                self.assertEqual(sorted(anno.name for anno in pruned_definition.sequenceAnnotations),
                    ['CDS', 'promoter', 'terminator'],
                    "Pruned ComponentDefinition should keep its three flat SequenceAnnotations and none for pBAD or L3S3P11.")
                self.assertEqual(len(pruned_definition.components), 0,
                    "Pruned ComponentDefinition does not contain exactly zero Components. Should contain none for pBAD or L3S3P11.")

    def test_curate_nand_circuit(self):
        VERSION = '1'
        MIN_TARGET_LENGTH = 2000

        nand_devices = {
            'https://hub.sd2e.org/user/sd2e/design/Strain_4_MG1655_Genomic_NAND_Circuit/1'
        }
        nand_sub_circuits = {
            CELLO + 'YFP_protein_production/1',
            CELLO + 'PhlF_pPhlF_repression/1',
            CELLO + 'IcaRA_protein_production/1',
            CELLO + 'PhlF_protein_production/1',
            CELLO + 'LacI_pTac_repression/1',
            CELLO + 'TetR_protein_production/1',
            CELLO + 'IcaRA_pIcaRA_repression/1',
            CELLO + 'LacI_protein_production/1'
        }

        for name, feature_library in self.feature_libraries():
            with self.subTest(library=name):
                target_doc = load_sbol(GENETIC_NAND)
                target_construct_library = FeatureLibrary([target_doc], True)

                self.annotate(feature_library, target_doc, target_construct_library,
                              MIN_TARGET_LENGTH)

                feature_pruner = FeaturePruner(feature_library)
                feature_pruner.prune(target_construct_library, 14, MIN_TARGET_LENGTH, False,
                                     feature_library, True, False)

                circuit_library = CircuitLibrary([load_sbol(CELLO_LIBRARY)])
                target_device_library = FeatureLibrary([target_doc], require_sequence=False)

                circuit_ID = 'nand_circuit'

                circuit_builder = CircuitBuilder(circuit_library)
                circuit_builder.build(circuit_ID, target_doc,
                    target_device_library.get_features(MIN_TARGET_LENGTH, True), VERSION)

                nand_circuit = target_doc.getModuleDefinition('/'.join([HOMESPACE, circuit_ID]))

                devices = {device.definition for device in nand_circuit.functionalComponents}
                sub_circuits = {sub_circuit.definition for sub_circuit in nand_circuit.modules}

                self.assertEqual(nand_devices - devices, set(),
                    "Inferred circuit is missing expected devices.")
                self.assertEqual(nand_sub_circuits - sub_circuits, set(),
                    "Inferred circuit is missing expected sub-circuits.")


if __name__ == '__main__':
    unittest.main()
