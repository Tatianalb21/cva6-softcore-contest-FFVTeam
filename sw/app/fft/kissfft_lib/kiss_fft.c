/*
 *  Copyright (c) 2003-2010, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

#include "_kiss_fft_guts.h"
/* The guts header contains all the multiplication and addition macros that are defined for
 fixed or floating point complex numbers.  It also delares the kf_ internal functions.
 */

static void kf_bfly2(
    kiss_fft_cpx *Fout,
    const size_t fstride,
    const kiss_fft_cfg st,
    int m)
{
    kiss_fft_cpx *Fout2 = Fout + m;
    kiss_fft_cpx *tw1 = st->twiddles;
    kiss_fft_cpx t;

    do
    {

#if defined(FIXED_POINT) && (FIXED_POINT != 32)
        // assembly inline format for R-type instructions
        // .insn r opcode, funct3, funct7, rd, rs1, rs2
        // custom0 opcode: 00 010 11 (0x0B)
        // CXMUL  - funct7/funct3 : 0000000 (0x00) / 000 (0x0)

        // assembly inline format for I-tyoe instructions
        // .insn i opcde, funct3, rd, rs1, imm12
        // : "=r"(rd)
        // : "r"(rs1), "i"(imm12));
        // custom1 opcode: 0101011 (0x2B)
        // FIXDIV - funct7/funct3 : 0101000 (0x28) / 000 (0x0)
        // Should be 14 (0xE) for FDIV(x,2) and 13 (0xD) for FDIV(x,4)

        int32_t fout_pack, fout2_pack, tw1_pack, t_pack, sub_pack;
        size_t tw_step_bytes = fstride * sizeof(*tw1);
        asm volatile(
            "lw %[foutv], 0(%[foutp])\n\t"
            "lw %[fout2v], 0(%[fout2p])\n\t"
            "lw %[twv], 0(%[tw1p])\n\t"
            ".insn i 0x2B, 0x0, %[foutv], %[foutv], 14\n\t" // C_FIXDIV(*Fout,2) -> FIXDIV
            //"lw %[fout2v], 0(%[fout2p])\n\t"
            ".insn i 0x2B, 0x0, %[fout2v], %[fout2v], 14\n\t" // C_FIXDIV(*Fout2,2) -> FIXDIV
            //"lw %[twv], 0(%[tw1p])\n\t"
            ".insn r 0x0B, 0x0, 0x00, %[tv], %[fout2v], %[twv]\n\t"  // C_MUL(t,*Fout2,*tw1) -> CXMUL
            ".insn r 0x0B, 0x4, 0x08, %[subv], %[foutv], %[tv]\n\t"  // C_SUB(*Fout2,*Fout,t) -> CXSUB
            ".insn r 0x0B, 0x5, 0x08, %[foutv], %[foutv], %[tv]\n\t" // C_ADDTO(*Fout,t) via CXADD with rd==rs1==foutv
            "sw %[subv], 0(%[fout2p])\n\t"
            "sw %[foutv], 0(%[foutp])\n\t"
            "add %[tw1p], %[tw1p], %[twstep]\n\t" // tw1 += fstride;
            "addi %[fout2p], %[fout2p], 4\n\t"    // ++Fout2;
            "addi %[foutp], %[foutp], 4\n\t"      // ++Fout;
            : [foutv] "=&r"(fout_pack),
              [fout2v] "=&r"(fout2_pack),
              [twv] "=&r"(tw1_pack),
              [tv] "=&r"(t_pack),
              [subv] "=&r"(sub_pack),
              [foutp] "+r"(Fout),
              [fout2p] "+r"(Fout2),
              [tw1p] "+r"(tw1)
            : [twstep] "r"(tw_step_bytes)
            : "memory");
#else
        C_FIXDIV(*Fout, 2);
        C_FIXDIV(*Fout2, 2);

        C_MUL(t, *Fout2, *tw1);

        tw1 += fstride;
        C_SUB(*Fout2, *Fout, t);
        C_ADDTO(*Fout, t);
        ++Fout2;
        ++Fout;
#endif

    } while (--m);
}

static void kf_bfly4(
    kiss_fft_cpx *Fout,
    const size_t fstride,
    const kiss_fft_cfg st,
    const size_t m)
{
    kiss_fft_cpx *tw1, *tw2, *tw3;
    kiss_fft_cpx scratch[6];
    size_t k = m;
    const size_t m2 = 2 * m;
    const size_t m3 = 3 * m;

    tw3 = tw2 = tw1 = st->twiddles;

    kiss_fft_cpx *fout1p = Fout + m;
    kiss_fft_cpx *fout2p = Fout + m2;
    kiss_fft_cpx *fout3p = Fout + m3;

    do
    {
#if defined(FIXED_POINT) && (FIXED_POINT != 32)
        int32_t fout0_pack, fout1_pack, fout2_pack, fout3_pack;
        int32_t tw1_pack, tw2_pack, tw3_pack;
        int32_t scratch0_pack, scratch1_pack, scratch2_pack;
        int32_t scratch3_pack, scratch4_pack, scratch5_pack;
        // kiss_fft_cpx *fout1p = Fout + m;
        // kiss_fft_cpx *fout2p = Fout + m2;
        // kiss_fft_cpx *fout3p = Fout + m3;
        asm volatile(
            "lw %[f0], 0(%[f0p])\n\t"
            "lw %[f1], 0(%[f1p])\n\t"
            "lw %[f2], 0(%[f2p])\n\t"
            "lw %[f3], 0(%[f3p])\n\t"
            "lw %[t1], 0(%[tw1p])\n\t"
            "lw %[t2], 0(%[tw2p])\n\t"
            "lw %[t3], 0(%[tw3p])\n\t"
            ".insn i 0x2B, 0x0, %[f0], %[f0], 13\n\t" // C_FIXDIV(*Fout,4) -> FIXDIV
            //"lw %[f1], 0(%[f1p])\n\t"
            ".insn i 0x2B, 0x0, %[f1], %[f1], 13\n\t" // C_FIXDIV(Fout[m],4) -> FIXDIV
            //"lw %[f2], 0(%[f2p])\n\t"
            ".insn i 0x2B, 0x0, %[f2], %[f2], 13\n\t" // C_FIXDIV(Fout[m2],4) -> FIXDIV
            //"lw %[f3], 0(%[f3p])\n\t"
            ".insn i 0x2B, 0x0, %[f3], %[f3], 13\n\t" // C_FIXDIV(Fout[m3],4) -> FIXDIV
            //"lw %[t1], 0(%[tw1p])\n\t"
            ".insn r 0x0B, 0x0, 0x00, %[s0], %[f1], %[t1]\n\t" // C_MUL(scratch[0],Fout[m],*tw1) -> CXMUL
            //"lw %[t2], 0(%[tw2p])\n\t"
            ".insn r 0x0B, 0x0, 0x00, %[s1], %[f2], %[t2]\n\t" // C_MUL(scratch[1],Fout[m2],*tw2) -> CXMUL
            //"lw %[t3], 0(%[tw3p])\n\t"
            ".insn r 0x0B, 0x0, 0x00, %[s2], %[f3], %[t3]\n\t" // C_MUL(scratch[2],Fout[m3],*tw3) -> CXMUL
            "sw %[s0], 0(%[s0p])\n\t"
            "lw %[s0], 0(%[s0p])\n\t"
            ".insn r 0x0B, 0x4, 0x08, %[s5], %[f0], %[s1]\n\t" // C_SUB(scratch[5],*Fout,scratch[1]) -> CXSUB
            ".insn r 0x0B, 0x5, 0x08, %[f0], %[f0], %[s1]\n\t" // C_ADDTO(*Fout,scratch[1]) via CXADD
            ".insn r 0x0B, 0x5, 0x08, %[s3], %[s0], %[s2]\n\t" // C_ADD(scratch[3],scratch[0],scratch[2]) -> CXADD
            ".insn r 0x0B, 0x4, 0x08, %[s4], %[s0], %[s2]\n\t" // C_SUB(scratch[4],scratch[0],scratch[2]) -> CXSUB
            ".insn r 0x0B, 0x4, 0x08, %[f2], %[f0], %[s3]\n\t" // C_SUB(Fout[m2],*Fout,scratch[3]) -> CXSUB
            ".insn r 0x0B, 0x5, 0x08, %[f0], %[f0], %[s3]\n\t" // C_ADDTO(*Fout,scratch[3]) via CXADD
            "sw %[s5], 0(%[s5p])\n\t"
            "sw %[s4], 0(%[s4p])\n\t"
            "sw %[f2], 0(%[f2p])\n\t"
            "sw %[f0], 0(%[f0p])\n\t"
            : [f0] "=&r"(fout0_pack),
              [f1] "=&r"(fout1_pack),
              [f2] "=&r"(fout2_pack),
              [f3] "=&r"(fout3_pack),
              [t1] "=&r"(tw1_pack),
              [t2] "=&r"(tw2_pack),
              [t3] "=&r"(tw3_pack),
              [s0] "=&r"(scratch0_pack),
              [s1] "=&r"(scratch1_pack),
              [s2] "=&r"(scratch2_pack),
              [s3] "=&r"(scratch3_pack),
              [s4] "=&r"(scratch4_pack),
              [s5] "=&r"(scratch5_pack)
            : [f0p] "r"(Fout),
              [f1p] "r"(fout1p),
              [f2p] "r"(fout2p),
              [f3p] "r"(fout3p),
              [tw1p] "r"(tw1),
              [tw2p] "r"(tw2),
              [tw3p] "r"(tw3),
              [s0p] "r"(&scratch[0]),
              [s1p] "r"(&scratch[1]),
              [s2p] "r"(&scratch[2]),
              [s4p] "r"(&scratch[4]),
              [s5p] "r"(&scratch[5])
            : "memory");
        ++fout1p;
        ++fout2p;
        ++fout3p;
        tw1 += fstride;
        tw2 += fstride * 2;
        tw3 += fstride * 3;
#else
        C_FIXDIV(*Fout, 4);
        C_FIXDIV(Fout[m], 4);
        C_FIXDIV(Fout[m2], 4);
        C_FIXDIV(Fout[m3], 4);
        C_MUL(scratch[0], Fout[m], *tw1);
        C_MUL(scratch[1], Fout[m2], *tw2);
        C_MUL(scratch[2], Fout[m3], *tw3);
        C_SUB(scratch[5], *Fout, scratch[1]);
        C_ADDTO(*Fout, scratch[1]);
        C_ADD(scratch[3], scratch[0], scratch[2]);
        C_SUB(scratch[4], scratch[0], scratch[2]);
        C_SUB(Fout[m2], *Fout, scratch[3]);
        tw1 += fstride;
        tw2 += fstride * 2;
        tw3 += fstride * 3;
        C_ADDTO(*Fout, scratch[3]);
#endif

        if (st->inverse)
        {
#if defined(FIXED_POINT) && (FIXED_POINT != 32)
            int32_t scratch5_pack, scratch4_pack, foutm_pack, foutm3_pack;
            asm volatile(
                "lw %[s5], 0(%[s5p])\n\t"
                "lw %[s4], 0(%[s4p])\n\t"
                ".insn r 0x0B, 0x1, 0x02, %[fm], %[s5], %[s4]\n\t"  // Fout[m]  = CXBFLY4MP(scratch[5],scratch[4])
                ".insn r 0x0B, 0x0, 0x02, %[fm3], %[s5], %[s4]\n\t" // Fout[m3] = CXBFLY4PM(scratch[5],scratch[4])
                "sw %[fm], 0(%[fmp])\n\t"
                "sw %[fm3], 0(%[fm3p])\n\t"
                : [s5] "=&r"(scratch5_pack),
                  [s4] "=&r"(scratch4_pack),
                  [fm] "=&r"(foutm_pack),
                  [fm3] "=&r"(foutm3_pack)
                : [s5p] "r"(&scratch[5]),
                  [s4p] "r"(&scratch[4]),
                  [fmp] "r"(&Fout[m]),
                  [fm3p] "r"(&Fout[m3])
                : "memory");
#else
            Fout[m].r = scratch[5].r - scratch[4].i;
            Fout[m].i = scratch[5].i + scratch[4].r;
            Fout[m3].r = scratch[5].r + scratch[4].i;
            Fout[m3].i = scratch[5].i - scratch[4].r;
#endif
        }
        else
        {
#if defined(FIXED_POINT) && (FIXED_POINT != 32)
            int32_t scratch5_pack, scratch4_pack, foutm_pack, foutm3_pack;
            asm volatile(
                "lw %[s5], 0(%[s5p])\n\t"
                "lw %[s4], 0(%[s4p])\n\t"
                ".insn r 0x0B, 0x0, 0x02, %[fm], %[s5], %[s4]\n\t"  // Fout[m]  = CXBFLY4PM(scratch[5],scratch[4])
                ".insn r 0x0B, 0x1, 0x02, %[fm3], %[s5], %[s4]\n\t" // Fout[m3] = CXBFLY4MP(scratch[5],scratch[4])
                "sw %[fm], 0(%[fmp])\n\t"
                "sw %[fm3], 0(%[fm3p])\n\t"
                : [s5] "=&r"(scratch5_pack),
                  [s4] "=&r"(scratch4_pack),
                  [fm] "=&r"(foutm_pack),
                  [fm3] "=&r"(foutm3_pack)
                : [s5p] "r"(&scratch[5]),
                  [s4p] "r"(&scratch[4]),
                  [fmp] "r"(&Fout[m]),
                  [fm3p] "r"(&Fout[m3])
                : "memory");
#else
            Fout[m].r = scratch[5].r + scratch[4].i;
            Fout[m].i = scratch[5].i - scratch[4].r;
            Fout[m3].r = scratch[5].r - scratch[4].i;
            Fout[m3].i = scratch[5].i + scratch[4].r;
#endif
        }
        ++Fout;
    } while (--k);
}

static void kf_bfly3(
    kiss_fft_cpx *Fout,
    const size_t fstride,
    const kiss_fft_cfg st,
    size_t m)
{
    size_t k = m;
    const size_t m2 = 2 * m;
    kiss_fft_cpx *tw1, *tw2;
    kiss_fft_cpx scratch[5];
    kiss_fft_cpx epi3;
    epi3 = st->twiddles[fstride * m];

    tw1 = tw2 = st->twiddles;

    do
    {
        C_FIXDIV(*Fout, 3);
        C_FIXDIV(Fout[m], 3);
        C_FIXDIV(Fout[m2], 3);

        C_MUL(scratch[1], Fout[m], *tw1);
        C_MUL(scratch[2], Fout[m2], *tw2);

        C_ADD(scratch[3], scratch[1], scratch[2]);
        C_SUB(scratch[0], scratch[1], scratch[2]);
        tw1 += fstride;
        tw2 += fstride * 2;

        Fout[m].r = Fout->r - HALF_OF(scratch[3].r);
        Fout[m].i = Fout->i - HALF_OF(scratch[3].i);

        C_MULBYSCALAR(scratch[0], epi3.i);

        C_ADDTO(*Fout, scratch[3]);

        Fout[m2].r = Fout[m].r + scratch[0].i;
        Fout[m2].i = Fout[m].i - scratch[0].r;

        Fout[m].r -= scratch[0].i;
        Fout[m].i += scratch[0].r;

        ++Fout;
    } while (--k);
}

static void kf_bfly5(
    kiss_fft_cpx *Fout,
    const size_t fstride,
    const kiss_fft_cfg st,
    int m)
{
    kiss_fft_cpx *Fout0, *Fout1, *Fout2, *Fout3, *Fout4;
    int u;
    kiss_fft_cpx scratch[13];
    kiss_fft_cpx *twiddles = st->twiddles;
    kiss_fft_cpx *tw;
    kiss_fft_cpx ya, yb;
    ya = twiddles[fstride * m];
    yb = twiddles[fstride * 2 * m];

    Fout0 = Fout;
    Fout1 = Fout0 + m;
    Fout2 = Fout0 + 2 * m;
    Fout3 = Fout0 + 3 * m;
    Fout4 = Fout0 + 4 * m;

    tw = st->twiddles;
    for (u = 0; u < m; ++u)
    {
        C_FIXDIV(*Fout0, 5);
        C_FIXDIV(*Fout1, 5);
        C_FIXDIV(*Fout2, 5);
        C_FIXDIV(*Fout3, 5);
        C_FIXDIV(*Fout4, 5);
        scratch[0] = *Fout0;

        C_MUL(scratch[1], *Fout1, tw[u * fstride]);
        C_MUL(scratch[2], *Fout2, tw[2 * u * fstride]);
        C_MUL(scratch[3], *Fout3, tw[3 * u * fstride]);
        C_MUL(scratch[4], *Fout4, tw[4 * u * fstride]);

        C_ADD(scratch[7], scratch[1], scratch[4]);
        C_SUB(scratch[10], scratch[1], scratch[4]);
        C_ADD(scratch[8], scratch[2], scratch[3]);
        C_SUB(scratch[9], scratch[2], scratch[3]);

        Fout0->r += scratch[7].r + scratch[8].r;
        Fout0->i += scratch[7].i + scratch[8].i;

        scratch[5].r = scratch[0].r + S_MUL(scratch[7].r, ya.r) + S_MUL(scratch[8].r, yb.r);
        scratch[5].i = scratch[0].i + S_MUL(scratch[7].i, ya.r) + S_MUL(scratch[8].i, yb.r);

        scratch[6].r = S_MUL(scratch[10].i, ya.i) + S_MUL(scratch[9].i, yb.i);
        scratch[6].i = -S_MUL(scratch[10].r, ya.i) - S_MUL(scratch[9].r, yb.i);

        C_SUB(*Fout1, scratch[5], scratch[6]);
        C_ADD(*Fout4, scratch[5], scratch[6]);

        scratch[11].r = scratch[0].r + S_MUL(scratch[7].r, yb.r) + S_MUL(scratch[8].r, ya.r);
        scratch[11].i = scratch[0].i + S_MUL(scratch[7].i, yb.r) + S_MUL(scratch[8].i, ya.r);
        scratch[12].r = -S_MUL(scratch[10].i, yb.i) + S_MUL(scratch[9].i, ya.i);
        scratch[12].i = S_MUL(scratch[10].r, yb.i) - S_MUL(scratch[9].r, ya.i);

        C_ADD(*Fout2, scratch[11], scratch[12]);
        C_SUB(*Fout3, scratch[11], scratch[12]);

        ++Fout0;
        ++Fout1;
        ++Fout2;
        ++Fout3;
        ++Fout4;
    }
}

/* perform the butterfly for one stage of a mixed radix FFT */
static void kf_bfly_generic(
    kiss_fft_cpx *Fout,
    const size_t fstride,
    const kiss_fft_cfg st,
    int m,
    int p)
{
    int u, k, q1, q;
    kiss_fft_cpx *twiddles = st->twiddles;
    kiss_fft_cpx t;
    int Norig = st->nfft;

    kiss_fft_cpx *scratch = (kiss_fft_cpx *)KISS_FFT_TMP_ALLOC(sizeof(kiss_fft_cpx) * p);
    if (scratch == NULL)
    {
        KISS_FFT_ERROR("Memory allocation failed.");
        return;
    }

    for (u = 0; u < m; ++u)
    {
        k = u;
        for (q1 = 0; q1 < p; ++q1)
        {
            scratch[q1] = Fout[k];
            C_FIXDIV(scratch[q1], p);
            k += m;
        }

        k = u;
        for (q1 = 0; q1 < p; ++q1)
        {
            int twidx = 0;
            Fout[k] = scratch[0];
            for (q = 1; q < p; ++q)
            {
                twidx += fstride * k;
                if (twidx >= Norig)
                    twidx -= Norig;
                C_MUL(t, scratch[q], twiddles[twidx]);
                C_ADDTO(Fout[k], t);
            }
            k += m;
        }
    }
    KISS_FFT_TMP_FREE(scratch);
}

static void kf_work(
    kiss_fft_cpx *Fout,
    const kiss_fft_cpx *f,
    const size_t fstride,
    int in_stride,
    int *factors,
    const kiss_fft_cfg st)
{
    kiss_fft_cpx *Fout_beg = Fout;
    const int p = *factors++; /* the radix  */
    const int m = *factors++; /* stage's fft length/p */
    const kiss_fft_cpx *Fout_end = Fout + p * m;

#ifdef _OPENMP
    // use openmp extensions at the
    // top-level (not recursive)
    if (fstride == 1 && p <= 5 && m != 1)
    {
        int k;

        // execute the p different work units in different threads
#pragma omp parallel for
        for (k = 0; k < p; ++k)
            kf_work(Fout + k * m, f + fstride * in_stride * k, fstride * p, in_stride, factors, st);
        // all threads have joined by this point

        switch (p)
        {
        case 2:
            // kf_bfly2(Fout, fstride, st, m);
        int n = m;
        kiss_fft_cpx *Fout2 = Fout + n;
        kiss_fft_cpx *tw1 = st->twiddles;
        // kiss_fft_cpx t;

        do
        {
            int32_t fout_pack, fout2_pack, tw1_pack, t_pack, sub_pack;
            size_t tw_step_bytes = fstride * sizeof(*tw1);
            asm volatile(
                "lw %[foutv], 0(%[foutp])\n\t"
                "lw %[fout2v], 0(%[fout2p])\n\t"
                "lw %[twv], 0(%[tw1p])\n\t"
                ".insn i 0x2B, 0x0, %[foutv], %[foutv], 14\n\t" // C_FIXDIV(*Fout,2) -> FIXDIV
                ".insn i 0x2B, 0x0, %[fout2v], %[fout2v], 14\n\t" // C_FIXDIV(*Fout2,2) -> FIXDIV
                ".insn r 0x0B, 0x0, 0x00, %[tv], %[fout2v], %[twv]\n\t"  // C_MUL(t,*Fout2,*tw1) -> CXMUL
                ".insn r 0x0B, 0x4, 0x08, %[subv], %[foutv], %[tv]\n\t"  // C_SUB(*Fout2,*Fout,t) -> CXSUB
                ".insn r 0x0B, 0x5, 0x08, %[foutv], %[foutv], %[tv]\n\t" // C_ADDTO(*Fout,t) via CXADD with rd==rs1==foutv
                "sw %[subv], 0(%[fout2p])\n\t"
                "sw %[foutv], 0(%[foutp])\n\t"
                "add %[tw1p], %[tw1p], %[twstep]\n\t" // tw1 += fstride;
                "addi %[fout2p], %[fout2p], 4\n\t"    // ++Fout2;
                "addi %[foutp], %[foutp], 4\n\t"      // ++Fout;
                : [foutv] "=&r"(fout_pack),
                  [fout2v] "=&r"(fout2_pack),
                  [twv] "=&r"(tw1_pack),
                  [tv] "=&r"(t_pack),
                  [subv] "=&r"(sub_pack),
                  [foutp] "+r"(Fout),
                  [fout2p] "+r"(Fout2),
                  [tw1p] "+r"(tw1)
                : [twstep] "r"(tw_step_bytes)
                : "memory");

        } while (--n);



            break;
        case 3:
            kf_bfly3(Fout, fstride, st, m);
            break;
        case 4:
            kf_bfly4(Fout, fstride, st, m);
            break;
        case 5:
            kf_bfly5(Fout, fstride, st, m);
            break;
        default:
            kf_bfly_generic(Fout, fstride, st, m, p);
            break;
        }
        return;
    }
#endif

    if (m == 1)
    {
        do
        {
            *Fout = *f;
            f += fstride * in_stride;
        } while (++Fout != Fout_end);
    }
    else
    {
        do
        {
            // recursive call:
            // DFT of size m*p performed by doing
            // p instances of smaller DFTs of size m,
            // each one takes a decimated version of the input
            kf_work(Fout, f, fstride * p, in_stride, factors, st);
            f += fstride * in_stride;
        } while ((Fout += m) != Fout_end);
    }

    Fout = Fout_beg;

    // // recombine the p smaller DFTs
    // switch (p)
    // {
    // case 2:
    //     kf_bfly2(Fout, fstride, st, m);
    //     break;
    // case 4:
    //     kf_bfly4(Fout, fstride, st, m);
    //     break;
    // case 3:
    //     kf_bfly3(Fout, fstride, st, m);
    //     break;
    // case 5:
    //     kf_bfly5(Fout, fstride, st, m);
    //     break;
    // default:
    //     kf_bfly_generic(Fout, fstride, st, m, p);
    //     break;
    // }

    switch (p)
    {
    case 2:
        // kf_bfly2(Fout, fstride, st, m);
        int n = m;
        kiss_fft_cpx *Fout2 = Fout + n;
        kiss_fft_cpx *tw1 = st->twiddles;
        // kiss_fft_cpx t;

        do
        {
            int32_t fout_pack, fout2_pack, tw1_pack, t_pack, sub_pack;
            size_t tw_step_bytes = fstride * sizeof(*tw1);
            asm volatile(
                "lw %[foutv], 0(%[foutp])\n\t"
                "lw %[fout2v], 0(%[fout2p])\n\t"
                "lw %[twv], 0(%[tw1p])\n\t"
                ".insn i 0x2B, 0x0, %[foutv], %[foutv], 14\n\t" // C_FIXDIV(*Fout,2) -> FIXDIV
                ".insn i 0x2B, 0x0, %[fout2v], %[fout2v], 14\n\t" // C_FIXDIV(*Fout2,2) -> FIXDIV
                ".insn r 0x0B, 0x0, 0x00, %[tv], %[fout2v], %[twv]\n\t"  // C_MUL(t,*Fout2,*tw1) -> CXMUL
                ".insn r 0x0B, 0x4, 0x08, %[subv], %[foutv], %[tv]\n\t"  // C_SUB(*Fout2,*Fout,t) -> CXSUB
                ".insn r 0x0B, 0x5, 0x08, %[foutv], %[foutv], %[tv]\n\t" // C_ADDTO(*Fout,t) via CXADD with rd==rs1==foutv
                "sw %[subv], 0(%[fout2p])\n\t"
                "sw %[foutv], 0(%[foutp])\n\t"
                "add %[tw1p], %[tw1p], %[twstep]\n\t" // tw1 += fstride;
                "addi %[fout2p], %[fout2p], 4\n\t"    // ++Fout2;
                "addi %[foutp], %[foutp], 4\n\t"      // ++Fout;
                : [foutv] "=&r"(fout_pack),
                  [fout2v] "=&r"(fout2_pack),
                  [twv] "=&r"(tw1_pack),
                  [tv] "=&r"(t_pack),
                  [subv] "=&r"(sub_pack),
                  [foutp] "+r"(Fout),
                  [fout2p] "+r"(Fout2),
                  [tw1p] "+r"(tw1)
                : [twstep] "r"(tw_step_bytes)
                : "memory");

        } while (--n);

        break;
    case 4:
        kf_bfly4(Fout, fstride, st, m);
        break;
    case 3:
        kf_bfly3(Fout, fstride, st, m);
        break;
    case 5:
        kf_bfly5(Fout, fstride, st, m);
        break;
    default:
        kf_bfly_generic(Fout, fstride, st, m, p);
        break;
    }
}

/*  facbuf is populated by p1,m1,p2,m2, ...
    where
    p[i] * m[i] = m[i-1]
    m0 = n                  */
static void kf_factor(int n, int *facbuf)
{
    int p = 4;
    double floor_sqrt;
    floor_sqrt = floor(sqrt((double)n));

    /*factor out powers of 4, powers of 2, then any remaining primes */
    do
    {
        while (n % p)
        {
            switch (p)
            {
            case 4:
                p = 2;
                break;
            case 2:
                p = 3;
                break;
            default:
                p += 2;
                break;
            }
            if (p > floor_sqrt)
                p = n; /* no more factors, skip to end */
        }
        n /= p;
        *facbuf++ = p;
        *facbuf++ = n;
    } while (n > 1);
}

/*
 *
 * User-callable function to allocate all necessary storage space for the fft.
 *
 * The return value is a contiguous block of memory, allocated with malloc.  As such,
 * It can be freed with free(), rather than a kiss_fft-specific function.
 * */
extern kiss_fft_cpx g_twiddles[512];
extern int g_factors[10];
kiss_fft_cfg kiss_fft_alloc(int nfft, int inverse_fft, void *mem, size_t *lenmem)
{

    KISS_FFT_ALIGN_CHECK(mem)

    kiss_fft_cfg st = NULL;
    size_t memneeded = KISS_FFT_ALIGN_SIZE_UP(sizeof(struct kiss_fft_state) + sizeof(kiss_fft_cpx) * (nfft - 1)); /* twiddle factors*/

    if (lenmem == NULL)
    {
        st = (kiss_fft_cfg)KISS_FFT_MALLOC(memneeded);
    }
    else
    {
        if (mem != NULL && *lenmem >= memneeded)
            st = (kiss_fft_cfg)mem;
        *lenmem = memneeded;
    }
    if (st)
    {
        int i;
        st->nfft = nfft;
        st->inverse = inverse_fft;

        // THE C_EXP OPERATIONS ARE PRECALCULATED

        st->twiddles = (kiss_fft_cpx *)&g_twiddles;
        st->factors = (int *)&g_factors;

        // for (i=0;i<nfft;++i) {
        //     const double pi=3.141592653589793238462643383279502884197169399375105820974944;
        //     double phase = -2*pi*i / nfft;
        //     if (st->inverse)
        //         phase *= -1;
        //     kf_cexp(st->twiddles+i, phase );
        // }

        // kf_factor(nfft,st->factors);
    }

    return st;
}

void kiss_fft_stride(kiss_fft_cfg st, const kiss_fft_cpx *fin, kiss_fft_cpx *fout, int in_stride)
{
    if (fin == fout)
    {
        // NOTE: this is not really an in-place FFT algorithm.
        // It just performs an out-of-place FFT into a temp buffer
        if (fout == NULL)
        {
            KISS_FFT_ERROR("fout buffer NULL.");
            return;
        }

        kiss_fft_cpx *tmpbuf = (kiss_fft_cpx *)KISS_FFT_TMP_ALLOC(sizeof(kiss_fft_cpx) * st->nfft);
        if (tmpbuf == NULL)
        {
            KISS_FFT_ERROR("Memory allocation error.");
            return;
        }

        kf_work(tmpbuf, fin, 1, in_stride, st->factors, st);
        memcpy(fout, tmpbuf, sizeof(kiss_fft_cpx) * st->nfft);
        KISS_FFT_TMP_FREE(tmpbuf);
    }
    else
    {
        kf_work(fout, fin, 1, in_stride, st->factors, st);
    }
}

void kiss_fft(kiss_fft_cfg cfg, const kiss_fft_cpx *fin, kiss_fft_cpx *fout)
{
    kiss_fft_stride(cfg, fin, fout, 1);
}

void kiss_fft_cleanup(void)
{
    // nothing needed any more
}

int kiss_fft_next_fast_size(int n)
{
    while (1)
    {
        int m = n;
        while ((m % 2) == 0)
            m /= 2;
        while ((m % 3) == 0)
            m /= 3;
        while ((m % 5) == 0)
            m /= 5;
        if (m <= 1)
            break; /* n is completely factorable by twos, threes, and fives */
        n++;
    }
    return n;
}