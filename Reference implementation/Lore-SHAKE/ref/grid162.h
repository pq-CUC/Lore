#ifndef LORE_GRID162_H
#define LORE_GRID162_H
#include <stdint.h>
#include <string.h>
#include "verify.h"
_Static_assert(LORE_T==2 && LORE_Q==257 && LORE_N==512 && LORE_K_VEC==4,"grid162 requires H-L1");
_Static_assert(LORE_CIPHERTEXTBYTES==630,"G162 ciphertext size");
#define G162_BASE UINT32_C(688747536) /* 162^4 */
static inline unsigned g162_distance(unsigned x,unsigned y) {
    unsigned a=(x+514u-y)%514u;
    return a+((0u-(a>257u)) & (514u-2u*a));
}
static inline unsigned g162_center(unsigned k,unsigned side) {
    return ((514u*k+1u)/3u+257u*side)%514u;
}
/* Ties go to the smallest digit, then grid zero. */
static inline unsigned g162_near(unsigned x,unsigned side,unsigned *score) {
    unsigned best=515u,digit=0;
    for(unsigned k=0;k<3;++k){
        unsigned d=g162_distance(x,g162_center(k,side));
        unsigned mask=0u-(d<best);
        digit^=(digit^k)&mask; best^=(best^d)&mask;
    }
    *score+=best;
    return digit;
}
static inline unsigned g162_digit(const poly_crt *p,unsigned off){
    unsigned score[2]={0},idx[2]={0,81};
    for(unsigned j=0,mul=1;j<4;++j,mul*=3){
        int32_t raw=p->q_poly.coeffs[off+j];
        unsigned q=(unsigned)(raw+257*128)%257u;
        unsigned t=(unsigned)p->t_poly.coeffs[off+j]&1u;
        unsigned x=q+257u*((q^t)&1u);
        for(unsigned side=0;side<2;++side)
            idx[side]+=mul*g162_near(x,side,&score[side]);
    }
    unsigned mask=0u-(score[1]<score[0]);
    return idx[0]^((idx[0]^idx[1])&mask);
}
static inline void g162_put(poly_crt *p,unsigned off,unsigned digit){
    unsigned side=digit/81u;
    for(unsigned j=0;j<4;j++,digit/=3u){
        unsigned x=g162_center(digit%3u,side);
        p->q_poly.coeffs[off+j]=(int16_t)(x%257u);
        p->t_poly.coeffs[off+j]=(int16_t)(x&1u);
    }
}
/* 128 base-162 digits, little endian, using 32 groups of four. */
static inline void g162_pack(uint8_t out[118],const poly_crt *p) {
    uint32_t words[30]={0};
    for(int i=31;i>=0;i--){
        uint64_t carry=0;
        for(int j=3;j>=0;j--)carry=carry*162+g162_digit(p,16*i+4*j);
        for(unsigned j=0;j<30;j++){
            carry+=(uint64_t)words[j]*G162_BASE;
            words[j]=(uint32_t)carry;carry>>=32;
        }
    }
    for(unsigned j=0;j<118;j++)out[j]=(uint8_t)(words[j/4]>>(8*(j%4)));
    lore_memzero(words,sizeof words);
}
static inline int g162_unpack(poly_crt *p,const uint8_t in[118]){
    uint32_t words[30]={0},invalid=0;
    for(unsigned j=0;j<118;j++)words[j/4]|=(uint32_t)in[j]<<(8*(j%4));
    for(unsigned i=0;i<32;i++){
        uint64_t carry=0;
        for(int j=29;j>=0;j--){
            uint64_t v=(carry<<32)|words[j];
            words[j]=(uint32_t)(v/G162_BASE);carry=v%G162_BASE;
        }
        for(unsigned j=0;j<4;j++,carry/=162u)g162_put(p,16*i+4*j,carry%162u);
    }
    for(unsigned j=0;j<30;j++)invalid|=words[j];
    return -(int)(invalid!=0);
}
#endif
