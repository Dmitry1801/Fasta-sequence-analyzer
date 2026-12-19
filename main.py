from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
import matplotlib.pyplot as plt

# Read FASTA file
record = SeqIO.read("sequence.fasta", "fasta")
dna = record.seq

print("ID:", record.id)
print("Description:", record.description)
print("DNA:", dna)

# Sequence length
length = len(dna)
print(f"Sequence length: {length} bp")

# GC content
gc = gc_fraction(dna) * 100
print(f"GC content: {gc:.2f}%")

# Protein translation
start = dna.find("ATG")

if start != -1:
    fragment = dna[start:]
    remainder = len(fragment) % 3
    fragment = fragment[:len(fragment) - remainder]

    protein = fragment.translate(to_stop=1)

    print("Protein:", protein)
    print("Protein length:", len(protein), "aa")
else:
    print("Start codon not found")

# Sliding-window GC content
window = 30
gc_values = []

for i in range(len(dna) - window + 1):
    fragment = dna[i:i + window]
    local_gc = gc_fraction(fragment) * 100
    gc_values.append(local_gc)

# Plot GC content
plt.plot(gc_values, label="Local GC content")
plt.axhline(gc, linestyle="--", label="Average GC content")

plt.title("Human insulin: GC content")
plt.xlabel("Window start position")
plt.ylabel("GC content (%)")
plt.legend()
plt.grid()

plt.savefig("gc_plot.png", dpi=300)
plt.show()