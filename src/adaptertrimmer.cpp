#include "adaptertrimmer.h"
#include <stdint.h>
#include <string.h>
#include "matcher.h"

namespace {

// Portable C++11 8-byte SWAR mismatch count (exact for all 256 byte values).
inline int countByteMismatches8(uint64_t a, uint64_t b) {
    uint64_t x = a ^ b;
    uint64_t nz = (x | ((x & 0x7F7F7F7F7F7F7F7FULL) + 0x7F7F7F7F7F7F7F7FULL)) & 0x8080808080808080ULL;
    return static_cast<int>(((nz >> 7) * 0x0101010101010101ULL) >> 56);
}

inline int countMismatchesBoundedSwar(const char* a, const char* b, int compareLen, int allowedMismatch) {
    int mismatch = 0, i = 0;
    for (; i + 8 <= compareLen; i += 8) {
        uint64_t va, vb;
        memcpy(&va, a + i, 8);
        memcpy(&vb, b + i, 8);
        mismatch += countByteMismatches8(va, vb);
        if (mismatch > allowedMismatch) return mismatch;
    }
    for (; i < compareLen; ++i) {
        if (a[i] != b[i] && ++mismatch > allowedMismatch) return mismatch;
    }
    return mismatch;
}

// Sweeps L = 2..maxL in O(maxL) time and O(1) space, returning the largest
// L in [minL, maxL] matching Matcher::matchWithOneInsertion(ins, norm, L, L/8 - 1), or -1.
int findBestOneInsertionLen(const char* ins, const char* norm, int minL, int maxL) {
    if (minL > maxL || maxL < 2) return -1;
    int a = (ins[0] != norm[0]) ? 1 : 0;
    int s = (ins[1] != norm[0]) ? 1 : 0;
    int minVal = a - s;
    int bestL = -1;
    for (int L = 2; L <= maxL; ++L) {
        s += (ins[L] != norm[L - 1]) ? 1 : 0;
        if (L >= minL && s + minVal <= (L >> 3) - 1) bestL = L;
        if (L < maxL) {
            a += (ins[L - 1] != norm[L - 1]) ? 1 : 0;
            if (a - s < minVal) minVal = a - s;
        }
    }
    return bestL;
}

}  // namespace

AdapterTrimmer::AdapterTrimmer(){
}


AdapterTrimmer::~AdapterTrimmer(){
}

bool AdapterTrimmer::trimByOverlapAnalysis(Read* r1, Read* r2, FilterResult* fr, int diffLimit, int overlapRequire, double diffPercentLimit) {
    OverlapResult ov = OverlapAnalysis::analyze(r1, r2, diffLimit, overlapRequire, diffPercentLimit);
    return trimByOverlapAnalysis(r1, r2, fr, ov);
}

bool AdapterTrimmer::trimByOverlapAnalysis(Read* r1, Read* r2, FilterResult* fr, OverlapResult ov, int frontTrimmed1, int frontTrimmed2) {
    // the insert ends where R2 starts, which is not the end of the overlap if one read is shorter than the insert
    int insertLen = ov.offset + r2->length();
    if(ov.overlapped && (ov.offset < 0 || r1->length() > insertLen + frontTrimmed2)) {

        //5'      ......frontTrimmed1......|------------------------------------------|----- 3'
        //3' -----|-------------------------------------------|......frontTrimmed2.....      5'

        int len1 = min(r1->length(), insertLen + frontTrimmed2);
        int len2 = min(r2->length(), insertLen + frontTrimmed1);
        string adapter1 = r1->mSeq->substr(len1, r1->length() - len1);
        string adapter2 = r2->mSeq->substr(len2, r2->length() - len2);

        if(_DEBUG) {
            cerr << adapter1 << endl;
            cerr << adapter2 << endl;
            cerr << "frontTrimmed2: " << frontTrimmed1 << endl;
            cerr << "frontTrimmed2: " << frontTrimmed2 << endl;
            cerr << "overlap:" << ov.offset << "," << ov.overlap_len << ", " << ov.diff << endl;
            r1->print();
            r2->reverseComplement()->print();
            cerr <<endl;
        }
        r1->resize(len1);
        r2->resize(len2);

        fr->addAdapterTrimmed(adapter1, adapter2);
        return true;
    }
    return false;
}

bool AdapterTrimmer::trimByMultiSequences(Read* r, FilterResult* fr, vector<string>& adapterList, bool isR2) {
    int matchReq = 4;
    if(adapterList.size() > 16)
        matchReq = 5;
    if(adapterList.size() > 256)
        matchReq = 6;
    bool trimmed = false;

    string* originalSeq = r->mSeq;
    for(int i=0; i<adapterList.size(); i++) {
        trimmed |= trimBySequence(r, fr, adapterList[i], isR2, matchReq);
    }

    return trimmed;
}

bool AdapterTrimmer::trimBySequence(Read* r, FilterResult* fr, string& adapterseq, bool isR2, int matchReq) {
    const int allowOneMismatchForEach = 8;

    int rlen = r->length();
    int alen = adapterseq.length();

    const char* adata = adapterseq.c_str();
    const char* rdata = r->mSeq->c_str();

    if(alen < matchReq)
        return false;

    int pos=0;
    bool found = false;
    int start = 0;
    if(alen >= 16)
        start = -4;
    else if(alen >= 12)
        start = -3;
    else if(alen >= 8)
        start = -2;
    uint64_t a0 = 0;
    if (alen >= 8) memcpy(&a0, adata, 8);
    // we start from negative numbers since the Illumina adapter dimer usually have the first A skipped as A-tailing
    // try exact match with hamming distance (no insertion of deletion)
    for(pos = start; pos<rlen-matchReq; pos++) {
        int cmplen = min(rlen - pos, alen);
        int allowedMismatch = cmplen/allowOneMismatchForEach;
        int mismatch;
        if (pos >= 0 && cmplen >= 8) {
            uint64_t r0;
            memcpy(&r0, rdata + pos, 8);
            mismatch = countByteMismatches8(a0, r0);
            if (mismatch <= allowedMismatch && cmplen > 8) {
                mismatch += countMismatchesBoundedSwar(adata + 8, rdata + pos + 8,
                                                       cmplen - 8, allowedMismatch - mismatch);
            }
        } else {
            int startOffset = pos < 0 ? -pos : 0;
            mismatch = countMismatchesBoundedSwar(adata + startOffset, rdata + startOffset + pos,
                                                  cmplen - startOffset, allowedMismatch);
        }
        if(mismatch <= allowedMismatch) {
            found = true;
            break;
        }
    }

    // if failed to exact match, we try one gap
    // to lower computational cost, we only allow one gap, and it's much enough for short reads
    // we try insertion in the sequence
    if(!found && rlen - matchReq - 1 > 0) {
        int minL = max(min(matchReq + 1, alen), 8);
        int maxL = min(rlen - 1, alen);
        int bestL = findBestOneInsertionLen(rdata, adata, minL, maxL);
        if (bestL >= 0) {
            found = true;
            pos = (bestL == maxL) ? 0 : (rlen - 1 - bestL);
        }
    }

    // if failed to exact match, and failed to match with one insertion in sequence
    // we then try deletion in the sequence
    if(!found && rlen - matchReq > 0) {
        int minL = max(min(matchReq + 1, alen - 1), 8);
        int maxL = min(rlen, alen - 1);
        int bestL = findBestOneInsertionLen(adata, rdata, minL, maxL);
        if (bestL >= 0) {
            found = true;
            pos = (bestL == maxL) ? 0 : (rlen - bestL);
        }
    }

    if(found) {
        if(pos < 0) {
            string adapter = adapterseq.substr(0, alen+pos);
            r->mSeq->resize(0);
            r->mQuality->resize(0);
            if(fr) {
                fr->addAdapterTrimmed(adapter, isR2);
            }

        } else {
            string adapter = r->mSeq->substr(pos, rlen-pos);
            r->resize(pos);
            if(fr) {
                fr->addAdapterTrimmed(adapter, isR2);
            }
        }
        return true;
    }

    return false;
}

bool AdapterTrimmer::test() {
    Read r("@name",
        "TTTTAACCCCCCCCCCCCCCCCCCCCCCCCCCCCAATTTTAAAATTTTCCCCGGGG",
        "+",
        "///EEEEEEEEEEEEEEEEEEEEEEEEEE////EEEEEEEEEEEEE////E////E");
    string adapter = "TTTTCCACGGGGATACTACTG";
    bool trimmed = AdapterTrimmer::trimBySequence(&r, NULL, adapter);
    if (*r.mSeq != "TTTTAACCCCCCCCCCCCCCCCCCCCCCCCCCCCAATTTTAAAA")
        return false;

    Read read("@name",
        "TTTTAACCCCCCCCCCCCCCCCCCCCCCCCCCCCAATTTTAAAATTTTCCCCGGGGAAATTTCCCGGGAAATTTCCCGGGATCGATCGATCGATCGAATTCC",
        "+",
        "///EEEEEEEEEEEEEEEEEEEEEEEEEE////EEEEEEEEEEEEE////E////EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE");
    vector<string> adapterList;
    adapterList.push_back("GCTAGCTAGCTAGCTA");
    adapterList.push_back("AAATTTCCCGGGAAATTTCCCGGG");
    adapterList.push_back("ATCGATCGATCGATCG");
    adapterList.push_back("AATTCCGGAATTCCGG");
    trimmed = AdapterTrimmer::trimByMultiSequences(&read, NULL, adapterList);
    if (*read.mSeq != "TTTTAACCCCCCCCCCCCCCCCCCCCCCCCCCCCAATTTTAAAATTTTCCCCGGGG") {
        cerr << read.mSeq << endl;
        return false;
    }

    // one read is shorter than the insert, for example after quality trimming
    string insert = "ACGTTGCAAGCTTAGGCATCCGATTACAGGTTGACCGTAACTGGATCTCAAGCGTCATGC";
    string rcInsert = Sequence::reverseComplement(&insert);
    string adapterR1 = "AGATCGGAAGAGCACACGTC";
    string adapterR2 = "AGATCGGAAGAGCGTCGTGT";
    string longR1 = insert + adapterR1;
    string longR2 = rcInsert + adapterR2;
    string qual(80, 'E');
    FilterResult fr(NULL, true);
    {
        // R1 has 40 bases of the 60 bp insert, R2 still has the full insert and must keep it
        Read r1("@name", insert.substr(0, 40).c_str(), "+", qual.substr(0, 40).c_str());
        Read r2("@name", longR2.c_str(), "+", qual.c_str());
        if(!AdapterTrimmer::trimByOverlapAnalysis(&r1, &r2, &fr, 5, 30, 0.2))
            return false;
        if(*r1.mSeq != insert.substr(0, 40) || *r2.mSeq != rcInsert)
            return false;
    }
    {
        // R2 has 40 bases of the 60 bp insert, R1 runs through the insert into the adapter
        Read r1("@name", longR1.c_str(), "+", qual.c_str());
        Read r2("@name", rcInsert.substr(0, 40).c_str(), "+", qual.substr(0, 40).c_str());
        if(!AdapterTrimmer::trimByOverlapAnalysis(&r1, &r2, &fr, 5, 30, 0.2))
            return false;
        if(*r1.mSeq != insert || *r2.mSeq != rcInsert.substr(0, 40))
            return false;
    }

    return true;
}