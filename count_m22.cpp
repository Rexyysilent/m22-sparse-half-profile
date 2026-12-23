// Exact count with no symmetry reduction. C++17 with GCC or Clang.
// g++ -std=c++17 -O3 -march=native -fopenmp count_m22.cpp -o count_m22
// ./count_m22
// Omit -fopenmp for a single-threaded build. All inputs are embedded.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Mask = std::uint64_t;
using Set = std::uint32_t;
using Counts = std::array<Mask, 40>;

constexpr int target[] = {6,12,18,24,30,35,39,42,45,53,58,62,66,70,80,90,100};
constexpr Mask expected[] = {616,27720,1564640,184800,12320,352,15246,277200,2793560,1386000};
int size_of(Mask x) { return __builtin_popcountll(x); }
void require(bool test) {
    if (!test) throw std::logic_error("Verification failed");
}

// Generate the blocks independently from a binary polynomial. Its name and
// properties are unnecessary: we check the entire design and graph below.
std::vector<Set> design() {
    std::vector<Set> blocks;
    for (Set m=0; m<4096; ++m) {
        Set w=0;
        for (int j=0; j<12; ++j)
            if ((m>>j)&1) w ^= 0xae3u<<j;
        if ((w>>22)==1 && size_of(w)==7)
            blocks.push_back(w & ((1u<<22)-1));
    }
    require(blocks.size()==77);
    for (Set b: blocks) {
        int deg=0;
        require(size_of(b)==6);
        for (Set c: blocks) {
            if (b==c) continue;
            require(size_of(b&c)==0 || size_of(b&c)==2);
            if (!(b&c)) ++deg;
        }
        require(deg==16);
    }
    for (int i=0; i<22; ++i)
        for (int j=0; j<i; ++j)
            for (int k=0; k<j; ++k) {
                Set triple=(1u<<i)|(1u<<j)|(1u<<k);
                int n=0;
                for (Set b: blocks) n += ((b&triple)==triple);
                require(n==1);
            }
    return blocks;
}

// Partition vertices at a point p. A mask of length 21 represents the blocks
// containing p (the star), and a mask of length 56 represents all others.
struct Search {
    int p;
    std::vector<Set> star, other;
    Set into_star[56]={}, star_at[22]={};
    Mask into_other[21]={}, neighbor[56]={}, other_at[22]={};
    Counts count{};
    Set selected=0;
    int m=0, limit=0, a=0, t=0, rhs=0;
    int order[56]={}, cost[56]={}, prefix[57]={};

    Search(const std::vector<Set>& blocks, int point):p(point) {
        for (Set v: blocks)
            ((v>>p)&1 ? star : other).push_back(v);
        require(star.size()==21 && other.size()==56);
        for (int j=0;j<56;++j) {
            for (int i=0;i<21;++i) if (!(other[j]&star[i])) {
                into_star[j]|=1u<<i;
                into_other[i]|=Mask(1)<<j;
            }
            for (int i=0;i<56;++i)
                if (!(other[j]&other[i])) neighbor[j]|=Mask(1)<<i;
            require(size_of(into_star[j])==6 && size_of(neighbor[j])==10);
        }
        for (int q=0;q<22;++q) {
            for (int i=0;i<21;++i) if (star[i]>>q&1) star_at[q]|=1u<<i;
            for (int i=0;i<56;++i) if (other[i]>>q&1) other_at[q]|=Mask(1)<<i;
        }
    }

    // Count each qualified set only at its FIRST qualifying point. In the
    // star at q no edge is internal, so b_q is a sum of induced degrees.
    bool first_point(Mask y) const {
        for (int q=0; q<p; ++q) {
            Set s=star_at[q]&selected;
            Mask u=other_at[q]&y;
            int k=size_of(s)+size_of(u);
            int b=0;
            for (;s;s&=s-1)
                b+=size_of(into_other[__builtin_ctz(s)]&y);
            for (;u;u&=u-1) {
                int j=__builtin_ctzll(u);
                b+=size_of(into_star[j]&selected)+size_of(neighbor[j]&y);
            }
            if (22*(a*b+k*k-t*k)<=rhs) return false;
        }
        return true;
    }

    void inspect(Mask y, int edges) {
        if (edges>limit || !first_point(y)) return;
        require(edges>=target[m-22] && m>=30);
        if (m==31 || m==38) {
            int min_degree=16;
            for (int i=0;i<21;++i) if (!(selected>>i&1))
                min_degree=std::min(min_degree,size_of(y&into_other[i]));
            for (int j=0;j<56;++j) if (!(y>>j&1))
                min_degree=std::min(min_degree,size_of(selected&into_star[j])+size_of(y&neighbor[j]));
            require(min_degree>=(m==31 ? 8 : 10));
        }
        ++count[edges==101 ? 39 : m];
    }

    // Partial edges never decrease. Any completion also costs at least the
    // sum of the next 'need' cheapest cross-edge prices.
    void visit(int pos, int need, int budget, int edges, Mask y) {
        if (!need) {
            inspect(y,edges);
            return;
        }
        for (int i=pos; i+need<=56; ++i) {
            int lower=prefix[i+need]-prefix[i];
            if (lower>budget || edges+lower>limit) break;
            int j=order[i];
            visit(i+1,need-1,budget-cost[i],edges+cost[i]+size_of(y&neighbor[j]),y|(Mask(1)<<j));
        }
    }

    void run() {
        for (selected=0; selected<(1u<<21); ++selected) {
            int k=size_of(selected);
            int hist[7]={}, price[56];
            for (int j=0;j<56;++j)
                ++hist[price[j]=size_of(selected&into_star[j])];
            bool sorted=false;
            for (m=22;m<=38;++m) {
                limit=target[m-22]+(m==38 ? 1 : (m>=30 ? 0 : -1));
                // Different coefficients from the Python proof at small m.
                a=m<30 ? 7 : 8;
                t=2*m-(m<30 ? 18 : 16);
                rhs=(12*a-4)*limit + 2*m*(m+2)-6*t*m;
                int numer=rhs-22*(k*k-t*k);
                if (numer<0) continue;
                int budget=numer/(22*a);
                int need=m-k;
                if (!sorted) {
                    int r=need, lower=0;
                    for (int i=0;r>0;++i) {
                        int chosen=std::min(r,hist[i]);
                        lower+=i*chosen;
                        r-=chosen;
                    }
                    if (lower>budget) continue;
                    int offset[7]={};
                    for (int i=1;i<7;++i) offset[i]=offset[i-1]+hist[i-1];
                    for (int i=0;i<56;++i) order[offset[price[i]]++]=i;
                    for (int i=0;i<56;++i) {
                        cost[i]=price[order[i]];
                        prefix[i+1]=prefix[i]+cost[i];
                    }
                    sorted=true;
                }
                visit(0,need,budget,0,0);
            }
        }
    }
};

int main() {
    auto blocks=design();
    std::array<Counts,22> subtotals{};
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic)
#endif
    for (int p=0;p<22;++p) {
        Search job(blocks,p);
        job.run();
        subtotals[p]=job.count;
    }
    Counts counts{};
    for (auto& row:subtotals)
        for (int i=0;i<40;++i) counts[i]+=row[i];
    std::cout<<"m  edges   labeled sets\n";
    for (int i=30;i<=39;++i) {
        std::cout<<(i==39 ? 38 : i)<<"  "<<(i==39 ? 101 : target[i-22])<<"   "<<counts[i]<<"\n";
        require(counts[i]==expected[i-30]);
    }
    std::cout<<"All 22 points checked. Counts and extension bounds agree.\n";
}
