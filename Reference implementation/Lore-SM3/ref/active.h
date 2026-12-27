#ifndef LORE_ACTIVE_H
#define LORE_ACTIVE_H
#include <stdint.h>
#include <string.h>
#include "verify.h"
enum { AC_COUNT = LORE_KAPPA+LORE_PARITY_BITS, AC_SKIP = LORE_N-AC_COUNT,
       AC_GROUP = LORE_LEVEL==4 ? 26 : 8,
       AC_RADIX = LORE_Q_LEVELS*LORE_T };
_Static_assert((LORE_LEVEL==2 && AC_COUNT==508 && AC_RADIX==4)||
               (LORE_LEVEL==3 && AC_COUNT==510 && AC_RADIX==8)||
               (LORE_LEVEL==4 && AC_COUNT==1022 && AC_RADIX==14),"BCH layout");
static inline unsigned ac_index(unsigned j) {
    return j+(j>=LORE_N-8 ? AC_SKIP:0);
}
static inline unsigned ac_recon(unsigned j){
    return (257u*j+LORE_Q_LEVELS/2u)/LORE_Q_LEVELS;
}
static inline unsigned ac_enc(unsigned q,unsigned t){
    unsigned j=((q*LORE_Q_LEVELS+128u)/257u)%LORE_Q_LEVELS;
    int d=(int)ac_recon(j)-(int)q;
    d+=257*(d < -128);d-=257*(d>128);
    return j*LORE_T+((t+(unsigned)d)&(LORE_T-1));
}
static inline void ac_put(poly_crt *p,unsigned i,unsigned x){
    p->q_poly.coeffs[i]=(int16_t)ac_recon(x/LORE_T);
    p->t_poly.coeffs[i]=(int16_t)(x%LORE_T);
}
static inline unsigned ac_get(const poly_crt *p,unsigned j){
    unsigned i=ac_index(j);
    unsigned q=(unsigned)((int32_t)p->q_poly.coeffs[i]+128*257)%257u;
    return ac_enc(q,(unsigned)p->t_poly.coeffs[i]);
}
static inline void ac_pack(uint8_t *out,const poly_crt *p){
    unsigned pos=0;
    for(unsigned first=0;first<AC_COUNT;first+=AC_GROUP){
        unsigned cnt=AC_COUNT-first;if(cnt>AC_GROUP)cnt=AC_GROUP;
        unsigned bits=LORE_LEVEL==4 ? (cnt==26?99:31) : cnt*(LORE_LEVEL==2?2:3);
        uint32_t w[4]={0};
        for(unsigned j=cnt;j--!=0;){
            uint64_t carry=ac_get(p,first+j);
            for(unsigned u=0;u<4;u++){
                carry+=(uint64_t)w[u]*AC_RADIX;
                w[u]=(uint32_t)carry;carry>>=32;
            }
        }
        for(unsigned j=0;j<bits;j++,pos++){
            if((pos&7u)==0u)out[pos/8]=0;
            out[pos/8]|=(uint8_t)(((w[j/32]>>(j%32))&1u)<<(pos%8));
        }
        lore_memzero(w,sizeof w);
    }
}
static inline int ac_unpack(poly_crt *p,const uint8_t *in){
    unsigned pos=0;uint32_t bad=0;
    memset(p,0,sizeof(*p));
    for(unsigned first=0;first<AC_COUNT;first+=AC_GROUP){
        unsigned cnt=AC_COUNT-first;if(cnt>AC_GROUP)cnt=AC_GROUP;
        unsigned bits=LORE_LEVEL==4 ? (cnt==26?99:31) : cnt*(LORE_LEVEL==2?2:3);
        uint32_t w[4]={0};
        for(unsigned j=0;j<bits;j++,pos++)w[j/32]|=((uint32_t)(in[pos/8]>>(pos%8))&1u)<<(j%32);
        for(unsigned j=0;j<cnt;j++){
            uint64_t carry=0;
            for(unsigned u=4;u--!=0;){
                uint64_t v=(carry<<32)|w[u];
                w[u]=(uint32_t)(v/AC_RADIX);carry=v%AC_RADIX;
            }
            ac_put(p,ac_index(first+j),(unsigned)carry);
        }
        bad|=w[0]|w[1]|w[2]|w[3];
    }
    if(pos%8)bad|=in[pos/8]>>(pos%8);
    return -(int)(bad!=0);
}
#endif
