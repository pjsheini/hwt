# Generates a small synthetic dataset: a random 20 kb "query genome", a ~4%
# diverged relative sampled as reads (sampleA), unrelated random reads (sampleB),
# and paired FASTQ reads from the query genome.
# Usage: python3 make_test_data.py OUTDIR
import random, sys
random.seed(7)
B="ACGT"
def mut(s,rate):
    return "".join(random.choice([b for b in B if b!=c]) if random.random()<rate else c for c in s)
def rc(s): return s[::-1].translate(str.maketrans("ACGT","TGCA"))
genome="".join(random.choice(B) for _ in range(20000))
relative=mut(genome,0.04)   # ~4% diverged relative in the "bat sample"
def reads(src,n,L=150):
    out=[]
    for _ in range(n):
        p=random.randrange(0,len(src)-L); r=src[p:p+L]
        if random.random()<0.5: r=rc(r)
        out.append(r)
    return out
import os
out=sys.argv[1] if len(sys.argv)>1 else "."; os.chdir(out); os.makedirs("db",exist_ok=True)
for name,src,n in [("sampleA",relative,600),("sampleB",None,1500)]:
    with open(f"db/{name}.fa","w") as f:
        rs = reads(src,n) if src else ["".join(random.choice(B) for _ in range(150)) for _ in range(n)]
        # sprinkle Ns and lowercase into a few reads
        for i,r in enumerate(rs):
            if i%97==0: r=r[:40]+"N"+r[41:]
            f.write(f">{name}_{i}\n{r}\n")
# paired query reads from genome
with open("q_1.fq","w") as f1, open("q_2.fq","w") as f2:
    for i in range(200):
        p=random.randrange(0,len(genome)-400)
        a=genome[p:p+150]; b=rc(genome[p+250:p+400])
        f1.write(f"@r{i}/1\n{a}\n+\n{'I'*150}\n"); f2.write(f"@r{i}/2\n{b}\n+\n{'I'*150}\n")
with open("genome.fa","w") as f:
    f.write(">query_genome\n")
    for i in range(0,len(genome),70): f.write(genome[i:i+70]+"\n")
