import subprocess
import tempfile
from .sbol_utils import sbol_sequence
from .Aligner import Aligner

class VSearchAligner(Aligner):
    def __init__(self, index_prefix):
        super().__init__(index_prefix)

    def align(self, query_sbol, output_path, exact_match=False):
        with tempfile.NamedTemporaryFile(mode='w+', suffix='.fasta', delete=False) as fasta_file:
            fasta_path = fasta_file.name
            seq = sbol_sequence(query_sbol)
            fasta_file.write(f">query_sequence\n{seq}\n")
        command = [
            'vsearch', '--usearch_global', fasta_path,
            '--db', f'{self.index_prefix}.udb',
            '--id', '0.95',
            '--mincols', '40',
            '--maxaccepts', '16', '--maxhits', '1',
            '--strand', 'both',
            '--userout', output_path,
            '--userfields', "query+target+id+alnlen+mism+opens+qlo+qhi+tlo+thi+ql+tl+ids"
        ]
        
        command_sam = [
            'vsearch', '--usearch_global', fasta_path,
            '--db', f'{self.index_prefix}.udb',
            '--id', '0.95',
            '--mincols', '40',
            '--maxaccepts', '16', '--maxhits', '1',
            '--strand', 'both',
            '--samout', f'{output_path}.sam'
        ]
        
        with open(output_path, 'w') as out, open(output_path + '.log', 'w') as err_log:
            subprocess.run(
                command,
                stderr=err_log,
                stdout=out,
                check=True
            )
        with open(f'{output_path}.sam', 'w') as out, open(f'{output_path}.sam.log', 'w') as err_log:
            subprocess.run(
                command_sam,
                stderr=err_log,
                stdout=out,
                check=True
            )
        # Left-join the userout table (target in column 1) to the SAM records
        # (reference in column 2), appending SAM columns 2, 5 and 16 (RNAME,
        # CIGAR and the first optional tag); write it as <output>.merged.txt.
        sam_by_target = {}
        with open(f'{output_path}.sam') as sam:
            for line in sam:
                if line.startswith('@') or not line.strip():
                    continue
                cols = line.rstrip('\n').split('\t')
                cols += [''] * (17 - len(cols))
                sam_by_target.setdefault(cols[2], []).append([cols[2], cols[5], cols[16]])
        with open(output_path) as user, open(f'{output_path}.merged.txt', 'w') as merged:
            for line in user:
                if not line.strip():
                    continue
                cols = line.rstrip('\n').split('\t')
                for extra in sam_by_target.get(cols[1], [['', '', '']]):
                    merged.write('\t'.join(cols + extra) + '\n')

        