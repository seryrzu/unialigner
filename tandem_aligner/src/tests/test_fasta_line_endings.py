"""Check that FASTA and FASTQ formatting preserve lengths and all CIGAR stages."""
import gzip
from pathlib import Path
import re
import subprocess
import sys
import tempfile


DATA = Path(__file__).resolve().parents[2] / 'test_dataset'
STAGES = ('cigar_primary.txt', 'cigar_recursive.txt', 'cigar.txt')


def align(binary, root, name, records, suffix):
    files = []
    for i, record in enumerate(records):
        path = root / f'{name}_{i}{suffix}'
        path.write_bytes(gzip.compress(record) if suffix.endswith('.gz') else record)
        files.append(path)
    output = root / name
    subprocess.run([binary, '--first', files[0], '--second', files[1], '-o', output],
                   check=True, stdout=subprocess.DEVNULL)
    log = (output / 'tandem_aligner.log').read_text()
    lengths = [int(n) for n in re.findall(r'Length (\d+), name', log)]
    return lengths, [(output / stage).read_bytes() for stage in STAGES]


def main(binary):
    sequences = [b''.join((DATA / name).read_bytes().splitlines()[1:])
                 for name in ('first.fasta', 'second.fasta')]
    lengths = list(map(len, sequences))
    lf = [b'>test\n' + b'\n'.join(seq[i:i+100] for i in range(0, len(seq), 100)) + b'\n'
          for seq in sequences]
    crlf = [text.replace(b'\n', b'\r\n') for text in lf]
    fastq = [b'@test\r\n' + seq[:100] + b'\r\n' + seq[100:] + b'\r\n+\r\n'
             + b'@' * (len(seq) - 1) + b'\r\n+\r\n' for seq in sequences]
    cases = {
        'lf': lf,
        'crlf': crlf,
        'only_second_crlf': [lf[0], crlf[1]],
        'mixed': [text.replace(b'\n', b'\r\n', 3) for text in lf],
        'no_final_newline': [text.rstrip(b'\r\n') for text in crlf],
        'blank_line': [text.replace(b'\r\n', b'\r\n \t\r\n', 2) for text in crlf],
        'gzip_crlf': crlf,
        'wrapped_fastq': fastq,
    }
    suffixes = {'gzip_crlf': '.fa.gz', 'wrapped_fastq': '.fq'}
    with tempfile.TemporaryDirectory() as tmp:
        baseline = None
        for name, records in cases.items():
            parsed, cigars = align(binary, Path(tmp), name, records, suffixes.get(name, '.fa'))
            if parsed != lengths:
                raise AssertionError(f'{name} parsed {parsed}, expected {lengths}')
            if baseline is None:
                baseline = cigars
            for stage, actual, expected in zip(STAGES, cigars, baseline):
                if actual != expected:
                    raise AssertionError(f'{name} changed {stage}')
            print(f'PASS {name}')


if __name__ == '__main__':
    main(Path(sys.argv[1]).resolve())
