#include "block_graph_tiling.h"
#include <algorithm>
#include <iostream>
#include <stdexcept>
using rabbitgraph::detail::minSpanPartition;
void require(bool p) {if (!p)throw std::runtime_error("minimum-span partition assertion failed");}
int main() {
    try {
        require(minSpanPartition({0,30,100,160,210,400},128,4096,false)==std::vector<uint32_t>({0,160,400}));
        require(minSpanPartition({0,20,70},128,4096,false)==std::vector<uint32_t>({0,70}));
        // Exhaustive integer boundary geometry, not simulated biological data.
        for (uint32_t length=1;length<900;++length) for (uint32_t step:{1,7,32,127}) {
            std::vector<uint32_t> cuts{0};
            for(uint32_t i=step;i<length;i+=step)cuts.push_back(i);
            cuts.push_back(length);
            auto a=minSpanPartition(cuts,64,256,false);
            require(a.front()==0 && a.back()==length);
            for(size_t i=1;i<a.size();++i) require(a[i]>a[i-1] && a[i]-a[i-1]<=256 &&
                                                 (length<64 || a[i]-a[i-1]>=64));
            for(auto &x:cuts)x=length-x;std::reverse(cuts.begin(),cuts.end());
            auto b=minSpanPartition(cuts,64,256,true);
            for(auto &x:a)x=length-x;std::reverse(a.begin(),a.end());
            require(a==b);
        }
        bool invalid=false;
        try{minSpanPartition({0,200},128,200,false);}catch(const std::exception &){invalid=true;}
        require(invalid);
        std::cout << "minimum-span boundary arithmetic passed\n";
    }catch(const std::exception &e){std::cerr<<e.what()<<'\n';return 1;}
}
