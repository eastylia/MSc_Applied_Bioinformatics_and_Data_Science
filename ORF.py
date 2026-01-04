DNA_START = "ATG"
RNA_START = "AUG"
DNA_STOPS = ["TAA", "TAG", "TGA"]
RNA_STOPS = ["UAA", "UAG", "UGA"]

# DNA complement
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
# Shine–Dalgarno for prokaryote sequence check
SD1 = "AGGAGG"
SD2 = "GGAGG"
def clean_up(text):
    # uppercase - keep only letters
    text = text.upper()
    new_text = ""
    for ch in text:
        if ch.isalpha():
            new_text += ch
    return new_text

def has_only_valid_letters(seq):
    valid = "ACGTU"
    for ch in seq:
        if ch not in valid:
            return False
    return True

def get_type(seq):
    has_t = ("T" in seq)
    has_u = ("U" in seq)

    if has_t and has_u:
        return "ERROR_MIXED"
    if (not has_t) and (not has_u):
        return "ERROR_AMBIG"
    if has_t and (not has_u):
        return "DNA"
    if has_u and (not has_t):
        return "RNA"
    return "ERROR"

def reverse_complement(seq):
    # reverse sequece, then complement
    rev = seq[::-1]
    rc = ""
    for ch in rev:
        rc += COMP[ch]
    return rc

def has_shine_dalgarno(seq, start_pos):
    # look up to 15 bases before the start codon
    begin = start_pos - 15
    if begin < 0:
        begin = 0
    upstream = seq[begin:start_pos]
    if (SD1 in upstream) or (SD2 in upstream):
        return True
    return False
def find_orfs(seq, seq_type):    
    orfs = []

    if seq_type == "DNA":
        start_codon = DNA_START
        stops = DNA_STOPS
    else:
        start_codon = RNA_START
        stops = RNA_STOPS

    n = len(seq)

    # scan nucleotide by nucleotide
    i = 0
    while i <= n - 3:
        triplet = seq[i:i+3]

        if triplet == start_codon:
            # found start codon at i
            prok = has_shine_dalgarno(seq, i)

            codons = []
            codons.append(triplet)

            j = i + 3
            found_stop = False

            # move by step 3 to find a stop codon
            while j <= n - 3:
                cod = seq[j:j+3]
                codons.append(cod)

                if cod in stops:
                    found_stop = True
                    break

                j += 3

            orf = {
                "start_index": i,
                "codons": codons,
                "complete": found_stop,
                "prokaryote_like": prok
            }
            orfs.append(orf)

            # continue scanning from i+1 (overlaps allowed)
            i = i + 1
        else:
            i = i + 1

    return orfs
def print_orfs(orfs, strand_name):
    if len(orfs) == 0:
        return False

    count = 1
    for orf in orfs:
        start_1based = orf["start_index"] + 1
        codon_count = len(orf["codons"])

        codon_text = ""
        for k in range(codon_count):
            codon_text += orf["codons"][k]
            if k != codon_count - 1:
                codon_text += "-"

        if orf["prokaryote_like"]:
            msg = "indeed an orf from a prokaryote"
        else:
            msg = "an orf not from a prokaryote"

        if orf["complete"] == False:
            msg = msg + " (incomplete ORF)"

        print("[" + strand_name + "] ORF " + str(count) + ": " + msg)
        print("  start position (1-based): " + str(start_1based))
        print("  number of codons (including stop if present): " + str(codon_count))
        print("  " + codon_text)
        count += 1

    return True

def process_one_sequence(raw):
    seq = clean_up(raw)

    if seq == "":
        print("error: empty sequence after cleaning")
        return

    if has_only_valid_letters(seq) == False:
        print("error: Sequence contains not valid letters")
        return

    seq_type = get_type(seq)
    if seq_type == "ERROR_MIXED":
        print("error: sequence not valid because of coexistence of T and U")
        return
    if seq_type == "ERROR_AMBIG":
        print("error: cannot decide whether dna or rna (neither T nor U exists)")
        return

    # extra checks (as in your spec)
    if "A" not in seq:
        print("sequence does not contain start/stop codon because A is missing")
        print("no ORF found")
        return
    if "C" not in seq:
        print("sequence does not contain C")
        print("no ORF found")
        return
    if "G" not in seq:
        print("this sequence does not contain a start codon (G missing)")
        print("no ORF found")
        return

    # "multiple letters do not exist" (very strict rule)
    if len(set(seq)) < 2:
        print("no ORF possible (multiple letters do not exist)")
        print("no ORF found")
        return

    if len(seq) < 9:
        print("this sequence cannot contain a minimal open reading frame (length < 9)")
        print("no ORF found")
        return

    found_any = False

    # forward strand
    orfs_forward = find_orfs(seq, seq_type)
    if print_orfs(orfs_forward, "forward"):
        found_any = True

    # reverse-complement for DNA
    if seq_type == "DNA":
        rc = reverse_complement(seq)
        orfs_rc = find_orfs(rc, "DNA")
        if print_orfs(orfs_rc, "reverse-complement"):
            found_any = True

    if found_any == False:
        print("no ORF found")

if __name__ == "__main__":
	mode = input("Single sequence (S) or batch (B)? ").strip().upper()

	if mode != "S" and mode != "B":
		print("error: please enter S or B")
		sys.exit(0)

	if mode == "S":
		raw_seq = input("Paste the sequence and press Enter:\n")
		process_one_sequence(raw_seq)

	else:
		sep = input("Type the separator and press Enter:\n")

		print("Paste all sequences with the separator between them.")
		print("Type END on a new line.")

		lines = []
		while True:
			line = input()
			if line == "END":
				break
			lines.append(line)

		all_text = "\n".join(lines)
		parts = all_text.split(sep)

		any_seq = False
		idx = 1
		for part in parts:
			if clean_up(part) != "":
				any_seq = True
				print("\n=== Sequence " + str(idx) + " ===")
				process_one_sequence(part)
			idx += 1

		if any_seq == False:
			print("error: no sequences found")
