#!/usr/bin/env python3
"""Exact verifier for the edge profile of the M22 graph. Python 3.10+, stdlib.

Run: python3 verify_m22.py
This is a finite enumeration using integer arithmetic. The graph, certificates,
and checked permutations are embedded. No network, solver or data file needed.
"""
from itertools import combinations
from math import comb


def check(ok, *context):
    if not ok:
        raise ArithmeticError(context)


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length()-1
        mask ^= b


def orbit(seed, maps):
    seen, queue = {seed}, [seed]
    for x in queue:
        for f in maps:
            y = f(x)
            if y not in seen:
                seen.add(y)
                queue.append(y)
    return seen


# Images of the 22 points, labelled 0,...,21. The last two fix point 0.
GEN = [
 (1,4,12,11,2,5,14,7,21,10,6,18,0,9,13,3,15,19,16,20,8,17),
 (0,20,4,5,18,14,10,8,12,9,2,19,17,15,21,6,13,7,16,1,3,11),
 (0,12,19,1,15,6,7,10,3,11,2,20,9,17,5,21,8,16,13,14,4,18),
]


def image(g, mask):
    return sum(1 << g[i] for i in bits(mask))


def make_graph():
    for g in GEN:
        check(sorted(g) == list(range(22)), "permutation")
    check(len(orbit(0, [g.__getitem__ for g in GEN])) == 22, "point orbit")
    blocks = sorted(orbit(0x571, [lambda z,g=g: image(g,z) for g in GEN]))
    check(len(blocks) == 77 and all(b.bit_count()==6 for b in blocks), "blocks")
    triples = [t for b in blocks for t in combinations(bits(b),3)]
    check(len(triples) == len(set(triples)) == comb(22,3), "Steiner property")
    for a,b in combinations(blocks,2):
        check((a & b).bit_count() in (0,2), "intersection")
    for g in GEN:
        check(sorted(image(g,b) for b in blocks) == blocks, "automorphism")
    adj = [sum(1 << j for j,c in enumerate(blocks) if b&c == 0) for b in blocks]
    for i in range(77):
        check(adj[i].bit_count() == 16, "regularity")
        for j in range(i):
            check((adj[i]&adj[j]).bit_count() == (0 if adj[i]>>j&1 else 4),
                  "common neighbors")
    return blocks, adj


BLOCKS, ADJ = make_graph()
ALL = (1<<77)-1
STAR = [i for i,b in enumerate(BLOCKS) if b&1]
OUTSIDE = [i for i,b in enumerate(BLOCKS) if not b&1]
check(len(STAR)==21 and len(OUTSIDE)==56, "star")
F = [0]*22 + [6,12,18,24,30,35,39,42,45,53,58,62,66,70,80,90,100]


def edges(x):
    return sum((ADJ[i] & x).bit_count() for i in bits(x))//2


def upper_bounds():
    # A starting mask followed by successive vertex additions. Each adjacent
    # pair also witnesses a line of the real (fractional) minimum profile.
    chains = [
      (0x10022c021940d8134241, [1,2,3,4,5]),
      (0x10022c223b41d0134349, [7]),
      (0x0055484102916026ef15, [35]),
      (0x10410410b0d7b417c381, [25,56,1,2]),
      (0x106426c03077ba161651, [15,30,42,43,1,2,3,5]),
    ]
    pairs = set()
    for x, additions in chains:
        check(0<=x<=ALL, "initial mask")
        for j in additions:
            check(0<=j<77 and not (x>>j&1), "addition")
            y=x|(1<<j)
            pairs.add((x.bit_count(),edges(x),edges(y)))
            x=y
    required = {(m,F[m],F[m+1]) for m in range(21,38) if m!=31}
    required.update([(31,53,61),(31,54,58),(38,100,110)])
    check(pairs==required, "witnesses", pairs ^ required)
    check(edges(sum(1<<i for i in STAR))==0, "independent star")


def edge_neighborhoods():
    # Open neighborhoods of the two ends of an edge, excluding the ends.
    bases=set()
    for i,j in combinations(range(77),2):
        if not (ADJ[i]>>j&1):
            continue
        ends=(1<<i)|(1<<j)
        base=(ADJ[i]|ADJ[j]) & ~ends
        check(base.bit_count()==30 and edges(base)==45, "edge construction")
        for v in range(77):
            expected=3 if base>>v&1 else 15 if ends>>v&1 else 8
            check((base&ADJ[v]).bit_count()==expected, "edge construction degrees")
        bases.add(base)
    check(len(bases)==616,"edge construction count")
    return bases


def odd_graphs():
    # A seven-set H that meets each block in 1 or 3 points gives 35 vertices.
    # Verify the induced Kneser graph KG(7,3) and the external degrees directly.
    cores=set()
    for points in combinations(range(22),7):
        h=sum(1<<i for i in points)
        if not all((b&h).bit_count() in (1,3) for b in BLOCKS):
            continue
        c=sum(1<<i for i,b in enumerate(BLOCKS) if (b&h).bit_count()==3)
        check(c.bit_count()==35 and len({BLOCKS[i]&h for i in bits(c)})==35, "triples")
        for i,j in combinations(bits(c),2):
            check(bool(ADJ[i]>>j&1)==(BLOCKS[i]&BLOCKS[j]&h==0), "odd graph")
        for i in range(77):
            check((ADJ[i]&c).bit_count()==(4 if c>>i&1 else 10), "core degrees")
        check(c not in cores, "distinct cores")
        cores.add(c)
    check(len(cores)==352, "core count")
    check(all((c&d).bit_count()<=23 for c,d in combinations(cores,2)),
          "large intersection of two 35-sets")
    return cores


def star_cores():
    # For v in a point-star P take (P - {v}) union the 16 neighbors of v.
    result=set()
    for p in range(22):
        star=sum(1<<i for i,h in enumerate(BLOCKS) if h>>p&1)
        for v in bits(star):
            c=(star^(1<<v)) | ADJ[v]
            check(c.bit_count()==36 and edges(c)==80, "star construction")
            for i in range(77):
                degree=(ADJ[i]&c).bit_count()
                expected=16 if i==v else 4 if star>>i&1 else 5 if c>>i&1 else 10
                check(degree==expected,"star construction degrees")
            result.add(c)
    check(len(result)==462,"star construction count")
    return result


def fast_action(g):
    # Precompute bit permutations on three groups of 7 star positions.
    check(g[0]==0, "fixing the star")
    perm=[STAR.index(BLOCKS.index(image(g,BLOCKS[i]))) for i in STAR]
    check(sorted(perm)==list(range(21)), "star action")
    a,b,c=[[sum(1<<perm[j+u] for j in bits(x)) for x in range(128)]
           for u in (0,7,14)]
    return lambda x: a[x&127] | b[(x>>7)&127] | c[x>>14]


def representatives():
    # Mark every one of the 2^21 masks. No assumed group order is needed.
    maps=[fast_action(g) for g in GEN[1:]]
    marked=bytearray(1<<21)
    reps=[]
    for z in range(1<<21):
        if marked[z]:
            continue
        group=orbit(z,maps)
        for y in group:
            check(not marked[y], "orbit overlap")
            marked[y]=1
        x=sum(1<<STAR[i] for i in bits(z))
        reps.append((x,len(group)))
    check(all(marked) and sum(n for x,n in reps)==1<<21, "coverage")
    return reps


def verify_size(m, reps, bases, odds, cores):
    # For X of size m, the local score at point p is a*b+k^2-t*k.
    # Sum over all points = (12a-4)*e(X) + 2m(m+2) - 6mt.
    # One point cannot exceed the mean. Map that point to 0.
    # Multipliers affect only speed; every inequality below is integer exact.
    a,t = (5,2*m-23) if m<30 else (8,2*m-16)
    limit=F[m] + (1 if m==38 else 0 if m>=30 else -1)
    rhs=(12*a-4)*limit + 2*m*(m+2)-6*m*t
    visited=0
    counts={}

    def examine(x):
        nonlocal visited
        visited+=1
        e=edges(x)
        if e>limit:
            return
        check(e>=F[m], "smaller set",m,e,hex(x))
        counts[e]=counts.get(e,0)+1
        if m in (30,31):
            removed=sum(1<<i for i in bits(x) if (ADJ[i]&x).bit_count()==8)
            check(removed.bit_count()==m-30 and (x^removed) in bases,"30 or 31",hex(x))
            check(min((ADJ[i]&x).bit_count() for i in bits(ALL^x))>=8,
                  "30 or 31 extension", hex(x))
        if 32<=m<=35:
            check(any(x&c==x and not edges(c^x) for c in odds),
                  "unknown 32-35",hex(x))
        if m>=36:
            extra=sum(1<<i for i in bits(x) if (ADJ[i]&x).bit_count()>=10)
            check((x^extra) in cores and edges(extra)==e-F[m],
                  "core decomposition",m,e,hex(x))
            check(all(((x^extra)&ADJ[i]).bit_count()==10 for i in bits(extra)),
                  "core attachment", m,e,hex(x))
            check(min((ADJ[i]&x).bit_count() for i in bits(ALL^x))>=10,
                  "external degree",m,e,hex(x))

    for x,_ in reps:
        k=x.bit_count()
        budget=(rhs-22*(k*k-t*k))//(22*a)
        if budget<0:
            continue
        # Cross edges are additive in the chosen vertices outside the star.
        items=sorted(((ADJ[i]&x).bit_count(),i) for i in OUTSIDE)
        sums=[0]
        for cost,i in items:
            sums.append(sums[-1]+cost)

        def visit(start,need,left,y):
            if need==0:
                examine(y)
                return
            for j in range(start,57-need):
                # Cheapest possible completion starting at j. Subsequent
                # windows cost at least as much because items are sorted.
                if sums[j+need]-sums[j]>left:
                    break
                price,v=items[j]
                visit(j+1,need-1,left-price,y|(1<<v))

        visit(0,m-k,budget,x)
    print(f"{m:2d}   {F[m]:3d}    {visited:10,d}   {counts}",flush=True)
    return visited


def check_counts():
    # In a d-regular triangle-free graph, count independent r-sets for r<=3
    # by including and excluding their edges. See the note for uniqueness.
    def independent(n,d,r):
        if r<2:
            return comb(n,r)
        if r==2:
            return comb(n,2)-n*d//2
        return comb(n,3)-(n*d//2)*(n-2)+n*comb(d,2)

    counts=[616,616*45]
    counts += [352*independent(35,4,35-m) for m in range(32,36)]
    for m in range(36,39):
        counts.append(352*independent(42,6,m-35)+462*independent(40,6,m-36))
    check(counts==[616,27720,1564640,184800,12320,352,15246,277200,2793560],
          "number of minimizers")
    print("Minimizers for sizes 30 through 38:",counts)
    check(352*126*(42-2*6)+462*120==1386000,"one-edge excess count")
    cut=[16*m-2*F[m] for m in range(39)]
    check(max(cut)==420 and cut[38]==408, "cuts")
    check([m for m,v in enumerate(cut) if v==420]==[35], "maximum cut size")


def main():
    upper_bounds()
    bases=edge_neighborhoods()
    odds=odd_graphs()
    stars=star_cores()
    reps=representatives()
    print("Graph and upper witnesses checked.")
    print("Base sets of sizes 30, 35, 36:",len(bases),len(odds),len(stars))
    print("Star representatives:",len(reps))
    print(" m   min    completions  surviving edge counts")
    n=sum(verify_size(m,reps,bases,odds,odds|stars) for m in range(22,39))
    print("Total completions:",n)
    check(len(reps)==242 and n==1195555, "enumeration totals")
    check_counts()
    print("All checks passed.")


if __name__=="__main__":
    main()
