// SIMD-accelerated functions for fastp using Google Highway.
// This file is compiled once per SIMD target via foreach_target.h.

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "src/simd.cpp"
#include <hwy/foreach_target.h>  // IWYU pragma: keep
#include <hwy/highway.h>

HWY_BEFORE_NAMESPACE();
namespace fastp_simd {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

// --- Highway version compatibility shims ---
// SumsOf2: pairwise widen-and-add (u8→u16, u16→u32). Added in Highway 1.1.0.
#if !defined(HWY_MAJOR) || HWY_MAJOR < 1 || (HWY_MAJOR == 1 && HWY_MINOR < 1)
template <class V>
HWY_API hn::VFromD<hn::Repartition<hwy::MakeWide<hn::TFromV<V>>, hn::DFromV<V>>>
SumsOf2Fallback(V v) {
    using T = hn::TFromV<V>;
    using TW = hwy::MakeWide<T>;
    using D = hn::DFromV<V>;
    using DW = hn::Repartition<TW, D>;
    const D d;
    const DW dw;
    const size_t N = hn::Lanes(d);
    HWY_ALIGN T buf[hn::MaxLanes(d)];
    hn::Store(v, d, buf);
    HWY_ALIGN TW wbuf[hn::MaxLanes(dw)];
    for (size_t i = 0; i < N / 2; ++i) {
        wbuf[i] = static_cast<TW>(buf[2 * i]) + static_cast<TW>(buf[2 * i + 1]);
    }
    return hn::Load(dw, wbuf);
}
#define SumsOf2 SumsOf2Fallback
#else
using hn::SumsOf2;
#endif

// ReduceSum: horizontal sum of all lanes to scalar. Added in Highway 1.0.5.
#if !defined(HWY_MAJOR) || (HWY_MAJOR == 0) || \
    (HWY_MAJOR == 1 && HWY_MINOR == 0 && (!defined(HWY_PATCH) || HWY_PATCH < 5))
template <class D, class V>
HWY_API hn::TFromD<D> ReduceSumFallback(D d, V v) {
    return hn::GetLane(hn::SumOfLanes(d, v));
}
#define ReduceSum ReduceSumFallback
#else
using hn::ReduceSum;
#endif
// --- End compatibility shims ---

void CountQualityMetricsImpl(const char* qualstr, const char* seqstr, int len,
                             char qualThreshold, int& lowQualNum, int& nBaseNum,
                             int& totalQual) {
    const hn::ScalableTag<uint8_t> d;
    const int N = hn::Lanes(d);

    const auto vThresh = hn::Set(d, static_cast<uint8_t>(qualThreshold));
    const auto vN = hn::Set(d, static_cast<uint8_t>('N'));
    const auto v33 = hn::Set(d, static_cast<uint8_t>(33));

    int lowQual = 0;
    int nBase = 0;
    int qualSum = 0;
    int i = 0;

    // Process in chunks, accumulating into wider types to avoid overflow.
    // Process in blocks of up to 255 vectors to avoid u16 overflow during
    // quality sum accumulation (255 * 255 = 65025 fits in u16).
    const int blockSize = 255 * N;

    for (int blockStart = 0; blockStart < len; blockStart += blockSize) {
        int blockEnd = blockStart + blockSize;
        if (blockEnd > len) blockEnd = len;

        // Use u16 accumulator for quality sum within this block.
        // SumsOf2 pairwise-adds adjacent u8 lanes into u16, avoiding
        // PromoteUpperTo which is unavailable on HWY_SCALAR.
        const hn::ScalableTag<uint16_t> d16;
        auto vQualSum16 = hn::Zero(d16);

        for (i = blockStart; i + N <= blockEnd; i += N) {
            const auto vQual = hn::LoadU(d, reinterpret_cast<const uint8_t*>(qualstr + i));
            const auto vSeq = hn::LoadU(d, reinterpret_cast<const uint8_t*>(seqstr + i));

            // Count bases with quality < threshold
            const auto maskLowQ = hn::Lt(vQual, vThresh);
            lowQual += hn::CountTrue(d, maskLowQ);

            // Count N bases
            const auto maskN = hn::Eq(vSeq, vN);
            nBase += hn::CountTrue(d, maskN);

            // Subtract 33 and accumulate quality into u16 accumulator.
            // SumsOf2 adds adjacent u8 pairs -> u16, works on all targets.
            const auto vQualAdj = hn::Sub(vQual, v33);
            vQualSum16 = hn::Add(vQualSum16, SumsOf2(vQualAdj));
        }

        // Reduce u16 accumulator to scalar via SumsOf2 -> u32 then ReduceSum
        const hn::ScalableTag<uint32_t> d32;
        qualSum += static_cast<int>(
            ReduceSum(d32, SumsOf2(vQualSum16)));
    }

    // Scalar tail
    for (; i < len; i++) {
        uint8_t qual = static_cast<uint8_t>(qualstr[i]);
        qualSum += qual - 33;
        if (qual < static_cast<uint8_t>(qualThreshold)) lowQual++;
        if (seqstr[i] == 'N') nBase++;
    }

    lowQualNum = lowQual;
    nBaseNum = nBase;
    totalQual = qualSum;
}

void ReverseComplementImpl(const char* src, char* dst, int len) {
    const hn::ScalableTag<uint8_t> d;
    const int N = hn::Lanes(d);

    // Complement via single table lookup on low nibble of ASCII code.
    // DNA base low nibbles: A/a=1, C/c=3, T/t=4, G/g=7, N=14.
    // Uppercase and lowercase share the same low nibble, so one table
    // handles both.  Unmapped nibbles default to 'N'.
    HWY_ALIGN static const uint8_t kComplement[16] = {
        'N', 'T', 'N', 'G', 'A', 'N', 'N', 'C',
        'N', 'N', 'N', 'N', 'N', 'N', 'N', 'N'
    };
    const auto table = hn::LoadDup128(d, kComplement);
    const auto vMask = hn::Set(d, static_cast<uint8_t>(0x0F));

    int i = 0;
    for (; i + N <= len; i += N) {
        const auto v = hn::LoadU(d, reinterpret_cast<const uint8_t*>(src + i));
        const auto indices = hn::And(v, vMask);
        const auto comp = hn::TableLookupBytes(table, indices);

        // Reverse and store at mirrored position
        const auto revComp = hn::Reverse(d, comp);
        hn::StoreU(revComp, d, reinterpret_cast<uint8_t*>(dst + len - i - N));
    }

    // Scalar tail
    for (; i < len; i++) {
        char base = src[i];
        char comp;
        switch (base) {
            case 'A': case 'a': comp = 'T'; break;
            case 'T': case 't': comp = 'A'; break;
            case 'C': case 'c': comp = 'G'; break;
            case 'G': case 'g': comp = 'C'; break;
            default: comp = 'N'; break;
        }
        dst[len - 1 - i] = comp;
    }
}

int CountAdjacentDiffsImpl(const char* data, int len) {
    if (len <= 1) return 0;

    const hn::ScalableTag<uint8_t> d;
    const int N = hn::Lanes(d);

    int diff = 0;
    int i = 0;

    // Compare data[i..i+N-1] with data[i+1..i+N]
    for (; i + N < len; i += N) {
        const auto v1 = hn::LoadU(d, reinterpret_cast<const uint8_t*>(data + i));
        const auto v2 = hn::LoadU(d, reinterpret_cast<const uint8_t*>(data + i + 1));
        const auto maskNe = hn::Ne(v1, v2);
        diff += hn::CountTrue(d, maskNe);
    }

    // Scalar tail
    for (; i < len - 1; i++) {
        if (data[i] != data[i + 1]) diff++;
    }

    return diff;
}

int CountMismatchesImpl(const char* a, const char* b, int len) {
    const hn::ScalableTag<uint8_t> d;
    const int N = hn::Lanes(d);

    int diff = 0;
    int i = 0;

    for (; i + N <= len; i += N) {
        const auto va = hn::LoadU(d, reinterpret_cast<const uint8_t*>(a + i));
        const auto vb = hn::LoadU(d, reinterpret_cast<const uint8_t*>(b + i));
        const auto maskNe = hn::Ne(va, vb);
        diff += hn::CountTrue(d, maskNe);
    }

    // Scalar tail
    for (; i < len; i++) {
        if (a[i] != b[i]) diff++;
    }

    return diff;
}

int CountMismatchesBoundedImpl(const char* a, const char* b, int len, int limit) {
    const hn::ScalableTag<uint8_t> d;
    const int N = hn::Lanes(d);

    int diff = 0;
    int i = 0;

    for (; i + N <= len; i += N) {
        const auto va = hn::LoadU(d, reinterpret_cast<const uint8_t*>(a + i));
        const auto vb = hn::LoadU(d, reinterpret_cast<const uint8_t*>(b + i));
        const auto maskNe = hn::Ne(va, vb);
        diff += hn::CountTrue(d, maskNe);
        if (diff > limit) return diff;
    }

    // Scalar tail
    for (; i < len; i++) {
        if (a[i] != b[i]) {
            diff++;
            if (diff > limit) return diff;
        }
    }

    return diff;
}

template <class D, class V>
HWY_INLINE int FindDelimWithVecs(D d, int N, V vNL, V vCR,
                                 const char* buf, int pos, int len) {
    int i = pos;
    for (; i + N <= len; i += N) {
        const auto v = hn::LoadU(d, reinterpret_cast<const uint8_t*>(buf + i));
        const auto mask = hn::Or(hn::Eq(v, vNL), hn::Eq(v, vCR));
        if (!hn::AllFalse(d, mask)) {
            return i + static_cast<int>(hn::FindKnownFirstTrue(d, mask));
        }
    }
    for (; i < len; ++i) {
        if (buf[i] == '\n' || buf[i] == '\r') return i;
    }
    return len;
}

int FindLineEndImpl(const char* buf, int len) {
    if (len <= 0) return 0;
    const hn::ScalableTag<uint8_t> d;
    return FindDelimWithVecs(d, static_cast<int>(hn::Lanes(d)),
                             hn::Set(d, static_cast<uint8_t>('\n')),
                             hn::Set(d, static_cast<uint8_t>('\r')),
                             buf, 0, len);
}

template <class D, class V>
HWY_INLINE int AdvanceLine(D d, int N, V vNL, V vCR, const char* buf,
                           int start, int len, int& lineEnd, bool& hitAnomaly) {
    int pos = FindDelimWithVecs(d, N, vNL, vCR, buf, start, len);
    if (pos == len) return -1;
    lineEnd = pos;
    if (buf[pos] == '\r') {
        if (pos + 1 >= len || buf[pos + 1] != '\n') {
            hitAnomaly = true;
            return -1;
        }
        return pos + 2;
    }
    return pos + 1;
}

void SliceFastqChunkImpl(const char* buf, int len, int maxReads,
                         int& readsFound, int& bytesConsumed, bool& hitAnomaly) {
    readsFound = 0;
    bytesConsumed = 0;
    hitAnomaly = false;
    if (len <= 0 || maxReads <= 0) return;

    const hn::ScalableTag<uint8_t> d;
    const int N = static_cast<int>(hn::Lanes(d));
    const auto vNL = hn::Set(d, static_cast<uint8_t>('\n'));
    const auto vCR = hn::Set(d, static_cast<uint8_t>('\r'));

    int lineStart = 0;
    while (readsFound < maxReads && lineStart < len) {
        int end0 = 0, end1 = 0, end2 = 0, end3 = 0;
        int next1 = AdvanceLine(d, N, vNL, vCR, buf, lineStart, len, end0, hitAnomaly);
        if (next1 < 0) break;
        if (end0 == lineStart || buf[lineStart] != '@') { hitAnomaly = true; break; }

        if (next1 >= len) break;
        int next2 = AdvanceLine(d, N, vNL, vCR, buf, next1, len, end1, hitAnomaly);
        if (next2 < 0) break;
        int seqLen = end1 - next1;

        if (next2 >= len) break;
        int next3;
        if (next2 + 1 < len && buf[next2] == '+' && buf[next2 + 1] == '\n') {
            next3 = next2 + 2;
        } else {
            next3 = AdvanceLine(d, N, vNL, vCR, buf, next2, len, end2, hitAnomaly);
            if (next3 < 0) break;
            if (end2 == next2 || buf[next2] != '+') { hitAnomaly = true; break; }
        }

        if (next3 >= len) break;
        int next4 = AdvanceLine(d, N, vNL, vCR, buf, next3, len, end3, hitAnomaly);
        if (next4 < 0) break;
        if ((end3 - next3) != seqLen) { hitAnomaly = true; break; }

        readsFound++;
        bytesConsumed = next4;
        lineStart = next4;
    }
}

// NOLINTNEXTLINE(google-readability-namespace-comments)
}  // namespace HWY_NAMESPACE
}  // namespace fastp_simd
HWY_AFTER_NAMESPACE();

// ---- Dynamic dispatch wrappers (compiled once) ----
#if HWY_ONCE

#include <cstdio>
#include <cstring>
#include <cstdint>

namespace fastp_simd {

HWY_EXPORT(CountQualityMetricsImpl);
HWY_EXPORT(ReverseComplementImpl);
HWY_EXPORT(CountAdjacentDiffsImpl);
HWY_EXPORT(CountMismatchesImpl);
HWY_EXPORT(CountMismatchesBoundedImpl);
HWY_EXPORT(FindLineEndImpl);
HWY_EXPORT(SliceFastqChunkImpl);

void countQualityMetrics(const char* qualstr, const char* seqstr, int len,
                         char qualThreshold, int& lowQualNum, int& nBaseNum,
                         int& totalQual) {
    HWY_DYNAMIC_DISPATCH(CountQualityMetricsImpl)(qualstr, seqstr, len,
                                                   qualThreshold, lowQualNum,
                                                   nBaseNum, totalQual);
}

void reverseComplement(const char* src, char* dst, int len) {
    HWY_DYNAMIC_DISPATCH(ReverseComplementImpl)(src, dst, len);
}

int countAdjacentDiffs(const char* data, int len) {
    return HWY_DYNAMIC_DISPATCH(CountAdjacentDiffsImpl)(data, len);
}

int countMismatches(const char* a, const char* b, int len) {
    return HWY_DYNAMIC_DISPATCH(CountMismatchesImpl)(a, b, len);
}

int countMismatchesBounded(const char* a, const char* b, int len, int limit) {
    return HWY_DYNAMIC_DISPATCH(CountMismatchesBoundedImpl)(a, b, len, limit);
}

int findLineEnd(const char* buf, int len) {
    return HWY_DYNAMIC_DISPATCH(FindLineEndImpl)(buf, len);
}

void sliceFastqChunk(const char* buf, int len, int maxReads,
                     int& readsFound, int& bytesConsumed, bool& hitAnomaly) {
    HWY_DYNAMIC_DISPATCH(SliceFastqChunkImpl)(buf, len, maxReads,
                                               readsFound, bytesConsumed,
                                               hitAnomaly);
}

// ---- Scalar reference implementations for testing ----

static void scalarCountQualityMetrics(const char* qualstr, const char* seqstr,
                                       int len, char qualThreshold,
                                       int& lowQualNum, int& nBaseNum,
                                       int& totalQual) {
    lowQualNum = 0;
    nBaseNum = 0;
    totalQual = 0;
    for (int i = 0; i < len; i++) {
        uint8_t q = static_cast<uint8_t>(qualstr[i]);
        totalQual += q - 33;
        if (q < static_cast<uint8_t>(qualThreshold)) lowQualNum++;
        if (seqstr[i] == 'N') nBaseNum++;
    }
}

static void scalarReverseComplement(const char* src, char* dst, int len) {
    for (int i = 0; i < len; i++) {
        char c;
        switch (src[i]) {
            case 'A': case 'a': c = 'T'; break;
            case 'T': case 't': c = 'A'; break;
            case 'C': case 'c': c = 'G'; break;
            case 'G': case 'g': c = 'C'; break;
            default: c = 'N'; break;
        }
        dst[len - 1 - i] = c;
    }
}

static int scalarCountAdjacentDiffs(const char* data, int len) {
    int diff = 0;
    for (int i = 0; i < len - 1; i++) {
        if (data[i] != data[i + 1]) diff++;
    }
    return diff;
}

static int scalarCountMismatches(const char* a, const char* b, int len) {
    int diff = 0;
    for (int i = 0; i < len; i++) {
        if (a[i] != b[i]) diff++;
    }
    return diff;
}

bool testSimd() {
    bool pass = true;

    // --- reverseComplement ---
    // Basic case
    {
        const char* in = "AAAATTTTCCCCGGGG";
        int len = 16;
        char out[16];
        reverseComplement(in, out, len);
        char ref[16];
        scalarReverseComplement(in, ref, len);
        if (memcmp(out, ref, len) != 0) {
            fprintf(stderr, "FAIL: reverseComplement basic\n");
            pass = false;
        }
    }
    // Mixed case
    {
        const char* in = "AaTtCcGgN";
        int len = 9;
        char out[9];
        reverseComplement(in, out, len);
        char ref[9];
        scalarReverseComplement(in, ref, len);
        if (memcmp(out, ref, len) != 0) {
            fprintf(stderr, "FAIL: reverseComplement mixed case\n");
            pass = false;
        }
    }
    // Empty
    {
        char out[1] = {'X'};
        reverseComplement("", out, 0);
        // Should not crash; out unchanged
    }
    // Length 1
    {
        char out[1];
        reverseComplement("A", out, 1);
        if (out[0] != 'T') {
            fprintf(stderr, "FAIL: reverseComplement len=1\n");
            pass = false;
        }
    }
    // Long string (> typical SIMD width) to exercise SIMD + tail
    {
        const char* in = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG";
        int len = 68;
        char out[68], ref[68];
        reverseComplement(in, out, len);
        scalarReverseComplement(in, ref, len);
        if (memcmp(out, ref, len) != 0) {
            fprintf(stderr, "FAIL: reverseComplement long string\n");
            pass = false;
        }
    }

    // --- countQualityMetrics ---
    // Basic
    {
        // qual: "IIIII" (phred 40 each), seq: "ACGTN"
        const char* qual = "IIIII";
        const char* seq = "ACGTN";
        int lowQ = 0, nBase = 0, totalQ = 0;
        countQualityMetrics(qual, seq, 5, '5', lowQ, nBase, totalQ);
        int refLowQ = 0, refNBase = 0, refTotalQ = 0;
        scalarCountQualityMetrics(qual, seq, 5, '5', refLowQ, refNBase, refTotalQ);
        if (lowQ != refLowQ || nBase != refNBase || totalQ != refTotalQ) {
            fprintf(stderr, "FAIL: countQualityMetrics basic (lowQ=%d/%d nBase=%d/%d totalQ=%d/%d)\n",
                    lowQ, refLowQ, nBase, refNBase, totalQ, refTotalQ);
            pass = false;
        }
    }
    // All low quality
    {
        const char* qual = "!!!!!!!!!!";  // phred 0
        const char* seq = "AAAAAAAAAA";
        int lowQ = 0, nBase = 0, totalQ = 0;
        countQualityMetrics(qual, seq, 10, '5', lowQ, nBase, totalQ);
        int refLowQ = 0, refNBase = 0, refTotalQ = 0;
        scalarCountQualityMetrics(qual, seq, 10, '5', refLowQ, refNBase, refTotalQ);
        if (lowQ != refLowQ || nBase != refNBase || totalQ != refTotalQ) {
            fprintf(stderr, "FAIL: countQualityMetrics all-low\n");
            pass = false;
        }
    }
    // Long string with mixed content
    {
        const char qual[] = "IIIIII!!!!!IIIII55555NNNNN!!!!!IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
        const char seq[]  = "ACGTNNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACG";
        int len = 68;
        int lowQ = 0, nBase = 0, totalQ = 0;
        countQualityMetrics(qual, seq, len, '5', lowQ, nBase, totalQ);
        int refLowQ = 0, refNBase = 0, refTotalQ = 0;
        scalarCountQualityMetrics(qual, seq, len, '5', refLowQ, refNBase, refTotalQ);
        if (lowQ != refLowQ || nBase != refNBase || totalQ != refTotalQ) {
            fprintf(stderr, "FAIL: countQualityMetrics long (lowQ=%d/%d nBase=%d/%d totalQ=%d/%d)\n",
                    lowQ, refLowQ, nBase, refNBase, totalQ, refTotalQ);
            pass = false;
        }
    }

    // --- countAdjacentDiffs ---
    // All same
    {
        int d = countAdjacentDiffs("AAAAAAAAAA", 10);
        if (d != 0) {
            fprintf(stderr, "FAIL: countAdjacentDiffs all-same got %d\n", d);
            pass = false;
        }
    }
    // All different
    {
        const char* s = "ACACACACAC";
        int d = countAdjacentDiffs(s, 10);
        int ref = scalarCountAdjacentDiffs(s, 10);
        if (d != ref) {
            fprintf(stderr, "FAIL: countAdjacentDiffs all-diff got %d expected %d\n", d, ref);
            pass = false;
        }
    }
    // Length 0 and 1
    {
        if (countAdjacentDiffs("A", 1) != 0) {
            fprintf(stderr, "FAIL: countAdjacentDiffs len=1\n");
            pass = false;
        }
        if (countAdjacentDiffs("", 0) != 0) {
            fprintf(stderr, "FAIL: countAdjacentDiffs len=0\n");
            pass = false;
        }
    }
    // Long string
    {
        const char* s = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG";
        int len = 68;
        int d = countAdjacentDiffs(s, len);
        int ref = scalarCountAdjacentDiffs(s, len);
        if (d != ref) {
            fprintf(stderr, "FAIL: countAdjacentDiffs long got %d expected %d\n", d, ref);
            pass = false;
        }
    }

    // --- countMismatches ---
    // Identical
    {
        const char* s = "ACGTACGTACGT";
        int d = countMismatches(s, s, 12);
        if (d != 0) {
            fprintf(stderr, "FAIL: countMismatches identical got %d\n", d);
            pass = false;
        }
    }
    // All different
    {
        int d = countMismatches("AAAA", "TTTT", 4);
        if (d != 4) {
            fprintf(stderr, "FAIL: countMismatches all-diff got %d\n", d);
            pass = false;
        }
    }
    // Long string
    {
        const char* a = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG";
        const char* b = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG";
        int d = countMismatches(a, b, 68);
        if (d != 0) {
            fprintf(stderr, "FAIL: countMismatches long-identical got %d\n", d);
            pass = false;
        }
    }
    {
        const char* a = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        const char* b = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
        int d = countMismatches(a, b, 66);
        if (d != 66) {
            fprintf(stderr, "FAIL: countMismatches long-alldiff got %d\n", d);
            pass = false;
        }
    }
    // Length 0
    {
        int d = countMismatches("A", "T", 0);
        if (d != 0) {
            fprintf(stderr, "FAIL: countMismatches len=0 got %d\n", d);
            pass = false;
        }
    }

    // --- countMismatchesBounded ---
    // Under limit
    {
        int d = countMismatchesBounded("ACGTACGT", "ACGTACGT", 8, 2);
        if (d != 0) {
            fprintf(stderr, "FAIL: countMismatchesBounded identical got %d\n", d);
            pass = false;
        }
    }
    // Exactly at limit
    {
        int d = countMismatchesBounded("AACG", "TTCG", 4, 2);
        if (d != 2) {
            fprintf(stderr, "FAIL: countMismatchesBounded at-limit got %d\n", d);
            pass = false;
        }
    }
    // Over limit (early exit)
    {
        int d = countMismatchesBounded("AAAA", "TTTT", 4, 1);
        if (d <= 1) {
            fprintf(stderr, "FAIL: countMismatchesBounded over-limit got %d\n", d);
            pass = false;
        }
    }
    // Long string, under limit
    {
        const char* a = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG";
        const char* b = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG";
        int d = countMismatchesBounded(a, b, 68, 5);
        if (d != 0) {
            fprintf(stderr, "FAIL: countMismatchesBounded long-identical got %d\n", d);
            pass = false;
        }
    }
    // Long string, over limit (should exit early)
    {
        const char* a = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        const char* b = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
        int d = countMismatchesBounded(a, b, 66, 3);
        if (d <= 3) {
            fprintf(stderr, "FAIL: countMismatchesBounded long-over got %d\n", d);
            pass = false;
        }
    }

    // --- findLineEnd ---
    {
        if (findLineEnd("", 0) != 0 || findLineEnd("ACGT\r\nNEXT", 10) != 4) {
            fprintf(stderr, "FAIL: findLineEnd empty/crlf\n");
            pass = false;
        }
        const int lens[] = {1, 2, 15, 16, 17, 31, 32, 33, 68};
        char buf[80];
        for (size_t li = 0; li < sizeof(lens) / sizeof(lens[0]); ++li) {
            int len = lens[li];
            memset(buf, 'A', static_cast<size_t>(len));
            bool ok = (findLineEnd(buf, len) == len);
            buf[0] = '\n'; ok = ok && (findLineEnd(buf, len) == 0);
            buf[0] = '\r'; ok = ok && (findLineEnd(buf, len) == 0);
            buf[0] = 'A';
            buf[len - 1] = '\n'; ok = ok && (findLineEnd(buf, len) == len - 1);
            buf[len - 1] = '\r'; ok = ok && (findLineEnd(buf, len) == len - 1);
            if (!ok) {
                fprintf(stderr, "FAIL: findLineEnd len=%d\n", len);
                pass = false;
            }
        }
    }

    // --- sliceFastqChunk ---
    {
        const char* fq =
            "@r0\n\n+\n\n"
            "@r1\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n+comment\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
            "@r2\r\nACGT\r\n+\r\nIIII\r\n";
        const int fqLen = static_cast<int>(strlen(fq));
        const struct {
            const char* name; const char* in; int maxR; int expR; int expC; bool expAnom;
        } cases[] = {
            {"empty", "", 10, 0, 0, false},
            {"normal", fq, 10, 3, fqLen, false},
            {"cap", fq, 2, 2, fqLen - 20, false},
            {"no_nl", "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII", 10, 1, 16, false},
            {"lone_cr", "@r1\rACGT\n+\nIIII\n", 10, 0, 0, true},
            {"blank", "\n@r1\nACGT\n+\nIIII\n", 10, 0, 0, true},
            {"bad_plus", "@r1\nACGT\n-\nIIII\n", 10, 0, 0, true},
            {"bad_len", "@r1\nACGT\n+\nIII\n", 10, 0, 0, true},
            {"trunc1", "@r1\n", 10, 0, 0, false},
            {"trunc2", "@r1\nACGT\n", 10, 0, 0, false},
            {"trunc3", "@r1\nACGT\n+\n", 10, 0, 0, false},
        };
        for (size_t ci = 0; ci < sizeof(cases) / sizeof(cases[0]); ++ci) {
            int reads = 0, consumed = 0;
            bool anomaly = false;
            sliceFastqChunk(cases[ci].in, static_cast<int>(strlen(cases[ci].in)),
                            cases[ci].maxR, reads, consumed, anomaly);
            if (reads != cases[ci].expR || consumed != cases[ci].expC || anomaly != cases[ci].expAnom) {
                fprintf(stderr, "FAIL: sliceFastqChunk %s (r=%d/%d c=%d/%d a=%d/%d)\n",
                        cases[ci].name, reads, cases[ci].expR, consumed, cases[ci].expC,
                        anomaly ? 1 : 0, cases[ci].expAnom ? 1 : 0);
                pass = false;
            }
        }
    }

    return pass;
}

}  // namespace fastp_simd

#endif  // HWY_ONCE
