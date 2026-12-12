import random,pathlib
p=pathlib.Path('data'); s=p/'SYN'
r=random.Random(11)
ref=''.join(r.choices('ACGT',k=103000)); alt=str.maketrans('ACGT','TGCA')
(p/'reference/mini.fa').write_text('>chr20\n'+''.join(ref[i:i+80]+'\n' for i in range(0,len(ref),80)))
vs=[1001,2101,3101,4201,5501,6751,7801,9101]
mut=list(ref)
for a in vs: mut[a-1]=ref[a-1].translate(alt)
hap=''.join(mut)
sam=open(p/'mini.sam','w');sam.write('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr20\tLN:103000\n@RG\tID:sim\tSM:SYN\tPL:ILLUMINA\tLB:sim\tPU:sim\n')
for i in range(13000):
 x=r.randrange(99500); size=max(285,min(480,int(r.gauss(370,25))))
 seq=ref if i%2 else hap
 pair=[x,x+size-150]; pair=[k+3000 if k>=75000 else k for k in pair]
 for j,k in enumerate(pair):
  q=seq[k:k+150]; cigar='150M'
  if k<75000<k+150:
   n=75000-k; q=seq[k:75000]+seq[78000:78000+150-n]; cigar=f'{n}M3000D{150-n}M'
  if j==1: size=k+150-pair[0]
  if j==0: size=pair[1]+150-k
  proper=size<600
  sam.write(f'r{i}\t{[99,147][j]-(0 if proper else 2)}\tchr20\t{k+1}\t60\t{cigar}\t=\t{pair[1-j]+1}\t{size*(1-2*j)}\t{q}\t'+'I'*150+'\tRG:Z:sim\n')
sam.close()
