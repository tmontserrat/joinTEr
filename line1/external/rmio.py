"""Streaming readers for original RepeatMasker text formats (no dependencies)."""
import gzip
import re

HEADER = re.compile(rb'^\s*\d+(?:\.\d+)?\s+\d+(?:\.\d+)?\s+\d+(?:\.\d+)?\s+\d+(?:\.\d+)?\s+\S+\s+\d+\s+\d+\s+\([-\d]+\)\s+')
HEADER_MULTI = re.compile(HEADER.pattern.replace(rb'\s', rb'[ \t]'), re.MULTILINE)

def byte_blocks(path):
    """Find record headers in chunks, retaining each record's original bytes.

    A partial final record is carried across reads, so no alignment is split
    at a chunk boundary. This avoids Python work on every DNA display line.
    """
    opener = gzip.open if str(path).endswith('.gz') else open
    buffer = b''
    with opener(str(path), 'rb') as f:
        for chunk in iter(lambda: f.read(8*1024*1024), b''):
            buffer += chunk
            matches = list(HEADER_MULTI.finditer(buffer))
            for first, second in zip(matches, matches[1:]):
                start, end = first.start(), second.start()
                line_end = buffer.find(b'\n', start)
                yield buffer[start:line_end].decode().split(), buffer[start:end]
            if matches:
                buffer = buffer[matches[-1].start():]
            if len(buffer) > 512*1024*1024:
                raise RuntimeError('Unexpected >512 MB record or unrecognized header')
    if buffer and HEADER.match(buffer):
        yield buffer[:buffer.find(b'\n')].decode().split(), buffer

def blocks(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    current = []
    header = None
    with opener(str(path), 'rb') as f:
        for line in f:
            if HEADER.match(line):
                if current:
                    yield header, current
                header, current = line.decode().split(), [line]
            elif header is not None:
                current.append(line)
        if current:
            yield header, current

def out_rows(path, chrom=None):
    allowed = None if chrom is None else ({chrom} if isinstance(chrom,str) else set(chrom))
    with open(str(path)) as f:
        for lineno, line in enumerate(f, 1):
            fields = line.split()
            if len(fields) >= 15 and fields[0].isdigit() and fields[5].isdigit():
                if allowed is None or fields[4] in allowed:
                    yield lineno - 3, fields, line.rstrip('\n')

def align_fields(fields):
    """Parse cross_match header. Its '+' strand is implicit (no '+' token)."""
    score, div, deletion, insertion, chrom, begin, end, qleft = fields[:8]
    reverse = fields[8] == 'C'
    idx = 9 if reverse else 8
    nameclass = fields[idx]
    model, _, cls = nameclass.partition('#')
    c1, cend, c3 = fields[idx+1:idx+4]
    cstart, cleft = (c3, c1) if reverse else (c1, c3)
    return dict(score=score, div=div, deletion=deletion, insertion=insertion,
                chrom=chrom, start=int(begin), end=int(end),
                strand='-' if reverse else '+', model=model, cls=cls,
                cons_start=int(cstart.strip('()')), cons_end=int(cend),
                cons_left=int(cleft.strip('()')), trailing=fields[idx+4:])
