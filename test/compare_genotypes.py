import gzip

pre = {}
post = {}
genotypes=set()

with gzip.open("MD7180s.genotype_preumi.txt.gz",'rt') as f:
    for l in f:
        l = l.strip()
        if len(l):
            insertion, genotype, _, _ = l.split("\t")
            pre[insertion] = genotype
            genotypes.add(genotype)
with gzip.open("MD7180s.genotype.txt.gz",'rt') as f:
    for l in f:
        l = l.strip()
        if len(l):
            insertion, genotype, _, _ = l.split("\t")
            post[insertion] = genotype
genotypes = list(genotypes)
gt_key = {genotypes[i]: i for i in range(len(genotypes))}
print(gt_key)
transition_matrix = [[0]*len(genotypes)]*len(genotypes)

all_i = set(pre.keys()) & set(post.keys())
same = 0
different = 0
transition_matrix = [[0 for _ in genotypes] for _ in genotypes]



for i in all_i:
    if pre[i] == post[i]:
        same += 1
    else:
        different += 1
    post_key = gt_key[post[i]]
    pre_key = gt_key[pre[i]]
    transition_matrix[pre_key][post_key] += 1
print(f"same genotype: {same}, different: {different}")
print(genotypes)
print(transition_matrix)
for name_from, i_from in gt_key.items():
    for name_to, i_to in gt_key.items():
        if i_from == i_to:
            print(f"{name_from}: {transition_matrix[i_from][i_to]} classified the same")
            continue
        if transition_matrix[i_from][i_to] == 0: continue
        print(f"{name_from}: {transition_matrix[i_from][i_to]} transitioned to {name_to}")