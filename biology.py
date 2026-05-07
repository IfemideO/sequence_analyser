# biology.py
# All biological logic: detection, transcription, translation, protein analysis

# ─────────────────────────────────────────────────────────────
# CODON TABLE — Standard Genetic Code
# Maps every 3-base mRNA codon to its amino acid
# ─────────────────────────────────────────────────────────────
CODON_TABLE = {
    # Phenylalanine
    'UUU': 'Phenylalanine', 'UUC': 'Phenylalanine',
    # Leucine
    'UUA': 'Leucine', 'UUG': 'Leucine',
    'CUU': 'Leucine', 'CUC': 'Leucine', 'CUA': 'Leucine', 'CUG': 'Leucine',
    # Isoleucine
    'AUU': 'Isoleucine', 'AUC': 'Isoleucine', 'AUA': 'Isoleucine',
    # Methionine (also the START codon)
    'AUG': 'Methionine',
    # Valine
    'GUU': 'Valine', 'GUC': 'Valine', 'GUA': 'Valine', 'GUG': 'Valine',
    # Serine
    'UCU': 'Serine', 'UCC': 'Serine', 'UCA': 'Serine', 'UCG': 'Serine',
    'AGU': 'Serine', 'AGC': 'Serine',
    # Proline
    'CCU': 'Proline', 'CCC': 'Proline', 'CCA': 'Proline', 'CCG': 'Proline',
    # Threonine
    'ACU': 'Threonine', 'ACC': 'Threonine', 'ACA': 'Threonine', 'ACG': 'Threonine',
    # Alanine
    'GCU': 'Alanine', 'GCC': 'Alanine', 'GCA': 'Alanine', 'GCG': 'Alanine',
    # Tyrosine
    'UAU': 'Tyrosine', 'UAC': 'Tyrosine',
    # STOP codons
    'UAA': 'STOP', 'UAG': 'STOP', 'UGA': 'STOP',
    # Histidine
    'CAU': 'Histidine', 'CAC': 'Histidine',
    # Glutamine
    'CAA': 'Glutamine', 'CAG': 'Glutamine',
    # Asparagine
    'AAU': 'Asparagine', 'AAC': 'Asparagine',
    # Lysine
    'AAA': 'Lysine', 'AAG': 'Lysine',
    # Aspartic acid
    'GAU': 'Aspartic acid', 'GAC': 'Aspartic acid',
    # Glutamic acid
    'GAA': 'Glutamic acid', 'GAG': 'Glutamic acid',
    # Cysteine
    'UGU': 'Cysteine', 'UGC': 'Cysteine',
    # Tryptophan
    'UGG': 'Tryptophan',
    # Arginine
    'CGU': 'Arginine', 'CGC': 'Arginine', 'CGA': 'Arginine', 'CGG': 'Arginine',
    'AGA': 'Arginine', 'AGG': 'Arginine',
    # Glycine
    'GGU': 'Glycine', 'GGC': 'Glycine', 'GGA': 'Glycine', 'GGG': 'Glycine',
}

# ─────────────────────────────────────────────────────────────
# AMINO ACID ABBREVIATIONS TABLE
# Full name → 3-letter code and 1-letter code
# ─────────────────────────────────────────────────────────────
AA_DATA = {
    'Alanine':       {'three': 'Ala', 'one': 'A'},
    'Arginine':      {'three': 'Arg', 'one': 'R'},
    'Asparagine':    {'three': 'Asn', 'one': 'N'},
    'Aspartic acid': {'three': 'Asp', 'one': 'D'},
    'Cysteine':      {'three': 'Cys', 'one': 'C'},
    'Glutamic acid': {'three': 'Glu', 'one': 'E'},
    'Glutamine':     {'three': 'Gln', 'one': 'Q'},
    'Glycine':       {'three': 'Gly', 'one': 'G'},
    'Histidine':     {'three': 'His', 'one': 'H'},
    'Isoleucine':    {'three': 'Ile', 'one': 'I'},
    'Leucine':       {'three': 'Leu', 'one': 'L'},
    'Lysine':        {'three': 'Lys', 'one': 'K'},
    'Methionine':    {'three': 'Met', 'one': 'M'},
    'Phenylalanine': {'three': 'Phe', 'one': 'F'},
    'Proline':       {'three': 'Pro', 'one': 'P'},
    'Serine':        {'three': 'Ser', 'one': 'S'},
    'Threonine':     {'three': 'Thr', 'one': 'T'},
    'Tryptophan':    {'three': 'Trp', 'one': 'W'},
    'Tyrosine':      {'three': 'Tyr', 'one': 'Y'},
    'Valine':        {'three': 'Val', 'one': 'V'},
}

# ─────────────────────────────────────────────────────────────
# STEP 1: CLEAN THE SEQUENCE
# Strips whitespace, FASTA headers, converts to uppercase
# ─────────────────────────────────────────────────────────────
def clean_sequence(raw):
    """
    Cleans raw input: removes FASTA header lines (starting with >),
    removes whitespace, converts to uppercase.
    """
    lines = raw.strip().split('\n')
    cleaned_lines = [line for line in lines if not line.strip().startswith('>')]
    sequence = ''.join(cleaned_lines).replace(' ', '').replace('\r', '').upper()
    return sequence


# ─────────────────────────────────────────────────────────────
# STEP 2: DETECT SEQUENCE TYPE
# Returns: 'DNA', 'RNA', or raises ValueError for invalid
# ─────────────────────────────────────────────────────────────
def detect_sequence(seq):
    """
    Detects whether a sequence is DNA or RNA.
    DNA: only A, T, G, C
    RNA: only A, U, G, C
    Returns a dict with keys: type, valid, reason, composition, gc_content
    """
    if not seq:
        return {'valid': False, 'reason': 'Sequence is empty.'}

    has_T = False
    has_U = False
    invalid_chars = []
    valid_bases = set('ATGCU')

    for base in seq:
        if base == 'T':
            has_T = True
        elif base == 'U':
            has_U = True
        elif base not in valid_bases:
            if base not in invalid_chars:
                invalid_chars.append(base)

    # Invalid characters found
    if invalid_chars:
        return {
            'valid': False,
            'reason': f"Invalid characters found: {', '.join(invalid_chars)}. "
                      f"Only A, T, G, C (for DNA) or A, U, G, C (for RNA) are allowed."
        }

    # Both T and U present — impossible in a real sequence
    if has_T and has_U:
        return {
            'valid': False,
            'reason': "Sequence contains both T (thymine) and U (uracil). "
                      "A real sequence cannot be both DNA and RNA simultaneously."
        }

    # Calculate base composition
    composition = {}
    for base in seq:
        composition[base] = composition.get(base, 0) + 1

    # GC content
    gc_count = composition.get('G', 0) + composition.get('C', 0)
    gc_content = round(gc_count / len(seq) * 100, 1)

    seq_type = 'RNA' if has_U else 'DNA'

    return {
        'valid': True,
        'type': seq_type,
        'length': len(seq),
        'composition': composition,
        'gc_content': gc_content,
        'explanation': (
            f"Your sequence was scanned base by base. "
            f"{'It contains uracil (U) and no thymine (T), identifying it as RNA — Ribonucleic Acid, the single-stranded messenger molecule produced during gene expression.' if seq_type == 'RNA' else 'It contains thymine (T) and no uracil (U), identifying it as DNA — Deoxyribonucleic Acid, the double-stranded molecule that stores your genetic code.'} "
            f"The GC content is {gc_content}% — a higher GC content means stronger bonds and a more thermally stable molecule."
        )
    }


# ─────────────────────────────────────────────────────────────
# STEP 3: TRANSCRIPTION — DNA → mRNA
# ─────────────────────────────────────────────────────────────
def transcribe(seq, strand_type, seq_type):
    """
    Produces an mRNA sequence from the input.

    If seq_type is 'RNA': input is already mRNA, return as-is.

    If strand_type is 'non-template':
        mRNA = input with T replaced by U
        (coding strand has same sequence as mRNA)

    If strand_type is 'template':
        mRNA = complement of each base, with T→U
        A→U, T→A, G→C, C→G
    """
    if seq_type == 'RNA':
        mrna = seq
        explanation = (
            "Your input is already an RNA sequence, so transcription has already occurred. "
            "The mRNA is your input sequence. Transcription is the process where DNA is "
            "converted to mRNA inside the cell nucleus — since you provided RNA directly, "
            "we use it as the mRNA for the next steps."
        )
    elif strand_type == 'non-template':
        mrna = seq.replace('T', 'U')
        explanation = (
            "You provided the non-template (coding/sense) strand. This strand has the same "
            "sequence as the mRNA that the cell produces — the only difference is that DNA "
            "uses thymine (T) while RNA uses uracil (U). So every T was replaced with U "
            "to produce the mRNA. RNA polymerase in a real cell would actually read the "
            "other strand (template strand), but produces this same sequence in RNA form."
        )
    else:  # template strand
        complement_map = {'A': 'U', 'T': 'A', 'G': 'C', 'C': 'G'}
        mrna = ''.join(complement_map.get(base, base) for base in seq)
        explanation = (
            "You provided the template (antisense) strand. RNA polymerase reads this strand "
            "from 3' to 5' and builds a complementary mRNA strand. Each base is matched to "
            "its RNA complement: A on the template becomes U in the mRNA, T becomes A, "
            "G becomes C, and C becomes G. The mRNA shown is the result of applying "
            "these complementary pairing rules across every base in your input."
        )

    return {
        'mrna': mrna,
        'explanation': explanation
    }


# ─────────────────────────────────────────────────────────────
# STEP 4: TRANSLATION — mRNA → Amino Acids
# ─────────────────────────────────────────────────────────────
def translate(mrna):
    """
    Reads the mRNA in triplets (codons) and returns:
    - A list of codon dicts: {codon, amino_acid, is_start, is_stop}
    - A list of amino acid names (no STOP)
    - Whether a start codon was found
    - Whether a stop codon was found
    """
    codons = []
    amino_acids = []

    # Find the AUG start codon
    start_index = mrna.find('AUG')
    found_start = start_index != -1

    # If no start codon, translate from position 0
    i = start_index if found_start else 0
    found_stop = False
    started = False

    while i + 2 < len(mrna):
        codon = mrna[i:i + 3]
        amino_acid = CODON_TABLE.get(codon, 'Unknown')
        is_start = (codon == 'AUG' and not started)
        is_stop = (amino_acid == 'STOP')

        codons.append({
            'codon': codon,
            'amino_acid': amino_acid,
            'is_start': is_start,
            'is_stop': is_stop
        })

        if is_start:
            started = True

        if is_stop:
            found_stop = True
            break

        if amino_acid != 'STOP':
            amino_acids.append(amino_acid)

        i += 3

    stop_msg = "A stop codon was found — translation ended there." if found_stop else \
               "No stop codon was found — translation ran to the end of the sequence."

    explanation = (
        "Translation is carried out by a ribosome, which attaches to the mRNA and reads it "
        "three bases at a time. Each group of three bases is called a codon. Each codon "
        "corresponds to a specific amino acid using the genetic code — a universal 'dictionary' "
        "shared by almost all living things on Earth. Translation begins at the start codon AUG "
        "(which always codes for Methionine) and ends when a stop codon (UAA, UAG, or UGA) is "
        f"reached. {stop_msg}"
    )

    return {
        'codons': codons,
        'amino_acids': amino_acids,
        'found_start': found_start,
        'found_stop': found_stop,
        'explanation': explanation
    }


# ─────────────────────────────────────────────────────────────
# STEP 5: POLYPEPTIDE CHAIN — Amino Acid Details
# ─────────────────────────────────────────────────────────────
def build_polypeptide(amino_acids):
    """
    Takes a list of amino acid names and returns a list of dicts
    with full name, 3-letter abbreviation, and 1-letter code.
    """
    chain = []
    for aa in amino_acids:
        abbr = AA_DATA.get(aa, {'three': '???', 'one': '?'})
        chain.append({
            'name': aa,
            'three': abbr['three'],
            'one': abbr['one']
        })

    unique_types = len(set(amino_acids))

    explanation = (
        "Amino acids are the building blocks of all proteins — there are 20 standard types, "
        "each with a unique chemical structure. During translation, each codon adds one amino "
        "acid to a growing chain called a polypeptide. The order matters enormously: it determines "
        "how the chain will fold into a 3D shape, and that shape determines the protein's function. "
        f"Your sequence produced {len(amino_acids)} amino acid(s) from {unique_types} distinct type(s)."
    )

    return {
        'chain': chain,
        'total': len(amino_acids),
        'unique_types': unique_types,
        'one_letter_seq': ''.join(a['one'] for a in chain),
        'explanation': explanation
    }


# ─────────────────────────────────────────────────────────────
# STEP 6: PROTEIN CHARACTERISATION
# ─────────────────────────────────────────────────────────────
def characterise_protein(amino_acids):
    """
    Analyses the amino acid composition and classifies basic properties.
    """
    if not amino_acids:
        return None

    counts = {}
    for aa in amino_acids:
        counts[aa] = counts.get(aa, 0) + 1

    most_common = sorted(counts.items(), key=lambda x: x[1], reverse=True)[0]

    acidic     = ['Aspartic acid', 'Glutamic acid']
    basic      = ['Arginine', 'Lysine', 'Histidine']
    hydrophobic = ['Alanine', 'Valine', 'Leucine', 'Isoleucine',
                   'Proline', 'Phenylalanine', 'Methionine', 'Tryptophan']

    acidic_count     = sum(1 for aa in amino_acids if aa in acidic)
    basic_count      = sum(1 for aa in amino_acids if aa in basic)
    hydrophobic_count = sum(1 for aa in amino_acids if aa in hydrophobic)

    if basic_count > acidic_count:
        charge = 'Basic (positively charged at neutral pH)'
    elif acidic_count > basic_count:
        charge = 'Acidic (negatively charged at neutral pH)'
    else:
        charge = 'Neutral'

    one_letter = ''.join(AA_DATA.get(aa, {}).get('one', '?') for aa in amino_acids)

    explanation = (
        "A protein is a polypeptide chain that has folded into a specific 3D shape. "
        "The folding is driven by interactions between amino acids — hydrophobic (water-repelling) "
        "residues cluster inward, charged residues interact with the watery environment. "
        "This shape determines the protein's function: enzymes speed up reactions, structural "
        "proteins provide support, signalling proteins carry messages between cells. "
        "The database lookup below searches UniProt — the world's leading protein database — "
        "to find known proteins with sequences similar to yours."
    )

    return {
        'total': len(amino_acids),
        'unique_types': len(counts),
        'counts': counts,
        'most_common': most_common,
        'acidic_count': acidic_count,
        'basic_count': basic_count,
        'hydrophobic_count': hydrophobic_count,
        'charge': charge,
        'one_letter_seq': one_letter,
        'explanation': explanation
    }


# ─────────────────────────────────────────────────────────────
# STEP 7: DATABASE LOOKUP — Query UniProt API
# ─────────────────────────────────────────────────────────────
import urllib.request
import json

def lookup_uniprot(one_letter_seq):
    """
    Queries the UniProt REST API for proteins matching the sequence.
    Uses the free UniProt search endpoint — no API key needed.
    Returns a list of result dicts or an error message.
    """
    if not one_letter_seq or len(one_letter_seq) < 2:
        return {'success': False, 'error': 'Sequence too short for a meaningful database search.'}

    try:
        # Search UniProt by sequence keyword
        query = urllib.parse.quote(one_letter_seq[:30])  # use first 30 AA
        url = f"https://rest.uniprot.org/uniprotkb/search?query={query}&format=json&size=3"

        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=10) as response:
            data = json.loads(response.read().decode())

        results = []
        for entry in data.get('results', []):
            name = (entry.get('proteinDescription', {})
                        .get('recommendedName', {})
                        .get('fullName', {})
                        .get('value', 'Unknown protein'))
            organism = entry.get('organism', {}).get('scientificName', 'Unknown organism')
            accession = entry.get('primaryAccession', '')
            # Get function annotation if available
            function_text = 'No function annotation available.'
            for comment in entry.get('comments', []):
                if comment.get('commentType') == 'FUNCTION':
                    texts = comment.get('texts', [])
                    if texts:
                        function_text = texts[0].get('value', function_text)
                        break

            results.append({
                'name': name,
                'organism': organism,
                'accession': accession,
                'function': function_text[:300] + ('...' if len(function_text) > 300 else ''),
                'url': f"https://www.uniprot.org/uniprot/{accession}" if accession else ''
            })

        return {'success': True, 'results': results}

    except Exception as e:
        return {
            'success': False,
            'error': f"Could not connect to UniProt: {str(e)}. "
                     f"You can search manually at https://www.uniprot.org"
        }


# Need this for the URL encoding above
import urllib.parse