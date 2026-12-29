"""Selected educational sequence utilities.
Portfolio adaptation of Pratham Patel's original Python coursework
(A09, A10, A11). Added basic input validation and a small self-test;
not a production sequence-analysis library.
"""
import re

gencode = {
'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M',
'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q',
'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_',
'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W'}

def gc_content(seq):
    """Return percentage GC for a non-empty, unambiguous DNA sequence."""
    seq = seq.strip().upper()
    if not seq or any(base not in "ACGT" for base in seq):
        raise ValueError("Expected non-empty DNA containing A, C, G and T.")
    return (seq.count("G") + seq.count("C")) / len(seq) * 100

def find_motif(seq, motif):
    """Return start positions (zero-based) of a regex motif."""
    return [match.start() for match in re.finditer(motif, seq.upper())]

def translate_dna(dna):
    """Translate complete codons; unknown codons map to X; stop is _."""
    dna = dna.strip().upper()
    return "".join(gencode.get(dna[i:i+3], "X") for i in range(0, len(dna)-2, 3))

if __name__ == "__main__":
    assert gc_content("ACGT") == 50.0
    assert find_motif("ATGATG", "ATG") == [0, 3]
    assert translate_dna("ATGGCTTAA") == "MA_"
    print("Sequence utility self-tests passed.")
