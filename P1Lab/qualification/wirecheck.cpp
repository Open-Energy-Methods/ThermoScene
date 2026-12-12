#include "P1Wire.h"
#include <fstream>
#include <vector>
#include <iterator>
#include <iostream>
#include <iomanip>
int main(int argc,char**argv){
 if(argc!=2&&argc!=3)return 3;
 std::ifstream f(argv[1],std::ios::binary);
 if(!f)return 3;
 std::vector<uint8_t> v((std::istreambuf_iterator<char>(f)),{}); TSIR::Meta m;
 if(!TSIR::parse(v.data(),v.size(),m))return 2;
 uint16_t lo=65535,hi=0;uint64_t total=0;
 std::vector<uint8_t> decoded;decoded.reserve(TSIR::Payload);
 for(size_t i=0;i<TSIR::Count;++i){auto c=TSIR::u16(v.data()+64+2*i);lo=lo<c?lo:c;hi=hi>c?hi:c;total+=c;decoded.push_back(uint8_t(c&255));decoded.push_back(uint8_t(c>>8));}
 if(argc==3){std::ofstream o(argv[2],std::ios::binary);o.write(reinterpret_cast<const char*>(decoded.data()),decoded.size());if(!o)return 3;}
 auto a=TSIR::palette(-1,false),b=TSIR::palette(2,false),g=TSIR::palette(.5,true);
 if(a.r!=10||a.g!=10||a.b!=35||b.r!=255||b.g!=255||b.b!=245||g.r!=128||g.g!=128||g.b!=128)return 4;
 std::cout<<m.source<<" "<<m.seq<<" "<<m.session<<" "<<m.stamp<<" "<<lo<<" "<<hi<<" "<<total<<" "<<std::setprecision(17)<<TSIR::celsius(lo)<<" "<<TSIR::celsius(hi)<<"\n";
}
