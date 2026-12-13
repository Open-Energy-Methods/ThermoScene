#pragma once
#include <cstdint>
#include <cstddef>
#include <cmath>
#include <algorithm>
namespace TSIR {
constexpr size_t W=160,H=120,Count=W*H,Payload=Count*2,Header=64,Size=Header+Payload;
inline uint16_t u16(const uint8_t* p){return uint16_t(p[0])|uint16_t(p[1])<<8;}
inline uint32_t u32(const uint8_t* p){return uint32_t(u16(p))|uint32_t(u16(p+2))<<16;}
inline uint64_t u64(const uint8_t* p){return uint64_t(u32(p))|uint64_t(u32(p+4))<<32;}
inline uint32_t crc32(const uint8_t* p,size_t n){uint32_t c=0xffffffffu; for(size_t i=0;i<n;++i){c^=p[i];for(int j=0;j<8;++j)c=(c>>1)^(0xedb88320u & (0u-(c&1u)));}return ~c;}
struct Meta {uint32_t source=0;uint64_t seq=0,stamp=0,session=0;};
inline bool parse(const uint8_t* p,size_t n,Meta& m){
 if(!p||n!=Size||p[0]!='T'||p[1]!='S'||p[2]!='I'||p[3]!='R'||u16(p+4)!=1||u16(p+6)!=Header||u16(p+8)!=W||u16(p+10)!=H||u32(p+16)!=Payload) return false;
 Meta v{u32(p+12),u64(p+20),u64(p+28),u64(p+36)};
 if((v.source!=1&&v.source!=2&&v.source!=4)||!v.seq||!v.stamp||!v.session) return false;
 for(size_t i=48;i<64;++i)if(p[i])return false;
 if(crc32(p+Header,Payload)!=u32(p+44))return false;
 m=v;return true;
}
inline double celsius(uint16_t code){return double(code)/64.0-273.15;}
struct RGB {uint8_t r,g,b;};
inline RGB palette(double t,bool gray){
    if(!std::isfinite(t))t=0;
    t=std::clamp(t,0.0,1.0);
    if(gray){auto g=uint8_t(std::lround(255*t));return {g,g,g};}
    constexpr RGB stops[]={{10,10,35},{35,28,92},{99,36,125},{174,49,94},{231,91,60},{250,166,63},{251,234,155},{255,255,245}};
    double u=t*7;int j=std::min(6,int(u));double f=u-j;
    auto lerp=[f](uint8_t a,uint8_t b){return uint8_t(std::lround(double(a)+(double(b)-a)*f));};
    return {lerp(stops[j].r,stops[j+1].r),lerp(stops[j].g,stops[j+1].g),lerp(stops[j].b,stops[j+1].b)};
}
}
