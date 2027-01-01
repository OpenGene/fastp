#include "seprocessor.h"
#include "fastqreader.h"
#include <iostream>
#include <unistd.h>
#include <functional>
#include <thread>
#include <chrono>
#include <cstring>
#include "util.h"
#include "jsonreporter.h"
#include "htmlreporter.h"
#include "adaptertrimmer.h"
#include "polyx.h"

namespace {

struct RecordSpan {
    const char* namePtr; int nameLen;
    const char* seqPtr;  int seqLen;
    const char* strandPtr; int strandLen;
    const char* qualPtr; int qualLen;
};

inline bool parseLine(const char*& ptr, const char* end, const char*& outPtr, int& outLen) {
    const char* nl = static_cast<const char*>(memchr(ptr, '\n', static_cast<size_t>(end - ptr)));
    if (!nl) return false;
    outPtr = ptr;
    outLen = static_cast<int>((nl > ptr && nl[-1] == '\r') ? (nl - ptr - 1) : (nl - ptr));
    ptr = nl + 1;
    return true;
}

inline bool parseRecordSpan(const char*& ptr, const char* end, RecordSpan& sp) {
    if (!parseLine(ptr, end, sp.namePtr, sp.nameLen) || ptr >= end) return false;
    if (!parseLine(ptr, end, sp.seqPtr, sp.seqLen) || ptr >= end) return false;
    if (ptr + 1 < end && ptr[0] == '+' && ptr[1] == '\n') {
        sp.strandPtr = ptr; sp.strandLen = 1; ptr += 2;
    } else if (!parseLine(ptr, end, sp.strandPtr, sp.strandLen)) {
        return false;
    }
    if (ptr >= end) return false;
    if (ptr + sp.seqLen < end && ptr[sp.seqLen] == '\n') {
        sp.qualPtr = ptr; sp.qualLen = sp.seqLen; ptr += sp.seqLen + 1;
    } else if (ptr + sp.seqLen + 1 < end && ptr[sp.seqLen] == '\r' && ptr[sp.seqLen + 1] == '\n') {
        sp.qualPtr = ptr; sp.qualLen = sp.seqLen; ptr += sp.seqLen + 2;
    } else if (!parseLine(ptr, end, sp.qualPtr, sp.qualLen)) {
        return false;
    }
    return true;
}

}  // namespace

struct WorkerScratch {
    Read workerRead;
    std::vector<RecordSpan> spans;

    WorkerScratch()
        : workerRead(new string(), new string(), new string(), new string()) {
        workerRead.mName->reserve(256);
        workerRead.mSeq->reserve(512);
        workerRead.mStrand->reserve(64);
        workerRead.mQuality->reserve(512);
        spans.reserve(PACK_SIZE);
    }
};

SingleEndProcessor::SingleEndProcessor(Options* opt){
    mOptions = opt;
    mPackInMemLimit = packInMemLimit(mOptions->thread);
    mReaderFinished = false;
    mFinishedThreads = 0;
    mFilter = new Filter(opt);
    mUmiProcessor = new UmiProcessor(opt);
    mLeftWriter =  NULL;
    mFailedWriter = NULL;

    mDuplicate = NULL;
    if(mOptions->duplicate.enabled) {
        mDuplicate = new Duplicate(mOptions);
    }

    mChunkLists = NULL;
    mWorkerWakes = NULL;
    mNumWorkers = 0;
    mPackReadCounter = 0;
    mPackProcessedCounter = 0;
    mReaderWaiting.store(false, std::memory_order_relaxed);
}

SingleEndProcessor::~SingleEndProcessor() {
    delete mFilter;
    if(mDuplicate) {
        delete mDuplicate;
        mDuplicate = NULL;
    }
    if(mChunkLists != NULL) {
        for(int t = 0; t < mNumWorkers; t++) {
            if(mChunkLists[t] != NULL) {
                while(mChunkLists[t]->canBeConsumed()) delete mChunkLists[t]->consume();
                delete mChunkLists[t];
            }
        }
        delete[] mChunkLists;
        mChunkLists = NULL;
    }
    delete[] mWorkerWakes;
    mWorkerWakes = NULL;
    for(size_t i = 0; i < mFreeChunks.size(); ++i) delete mFreeChunks[i];
    mFreeChunks.clear();
}

void SingleEndProcessor::initOutput() {
    if(!mOptions->failedOut.empty())
        mFailedWriter = new WriterThread(mOptions, mOptions->failedOut);
    if(mOptions->out1.empty() && !mOptions->outputToSTDOUT)
        return;
    mLeftWriter = new WriterThread(mOptions, mOptions->out1, mOptions->outputToSTDOUT);
}

void SingleEndProcessor::closeOutput() {
    if(mLeftWriter) {
        delete mLeftWriter;
        mLeftWriter = NULL;
    }
    if(mFailedWriter) {
        delete mFailedWriter;
        mFailedWriter = NULL;
    }
}

void SingleEndProcessor::initConfig(ThreadConfig* config) {
    if(mOptions->out1.empty())
        return;

    if(mOptions->split.enabled) {
        config->initWriterForSplit();
    }
}

bool SingleEndProcessor::process(){
    if(!mOptions->split.enabled)
        initOutput();

    mNumWorkers = mOptions->thread;
    size_t ringCap = static_cast<size_t>(mPackInMemLimit) + 4;
    mChunkLists = new BoundedSpscRing<RawChunk*>*[mNumWorkers];
    mWorkerWakes = new WorkerWake[mNumWorkers];

    ThreadConfig** configs = new ThreadConfig*[mOptions->thread];
    for(int t=0; t<mOptions->thread; t++){
        mChunkLists[t] = new BoundedSpscRing<RawChunk*>(ringCap);
        configs[t] = new ThreadConfig(mOptions, t, false);
        initConfig(configs[t]);
    }

    std::thread readerThread(std::bind(&SingleEndProcessor::readerTask, this));

    std::thread** threads = new thread*[mOptions->thread];
    for(int t=0; t<mOptions->thread; t++){
        threads[t] = new std::thread(std::bind(&SingleEndProcessor::processorTask, this, configs[t]));
    }

    std::thread* leftWriterThread = NULL;
    std::thread* failedWriterThread = NULL;
    if(mLeftWriter)
        leftWriterThread = new std::thread(std::bind(&SingleEndProcessor::writerTask, this, mLeftWriter));
    if(mFailedWriter)
        failedWriterThread = new std::thread(std::bind(&SingleEndProcessor::writerTask, this, mFailedWriter));

    readerThread.join();
    for(int t=0; t<mOptions->thread; t++){
        threads[t]->join();
    }

    if(!mOptions->split.enabled) {
        if(leftWriterThread)
            leftWriterThread->join();
        if(failedWriterThread)
            failedWriterThread->join();
    }

    if(mOptions->verbose)
        loginfo("start to generate reports\n");

    // merge stats and read filter results
    vector<Stats*> preStats;
    vector<Stats*> postStats;
    vector<FilterResult*> filterResults;
    for(int t=0; t<mOptions->thread; t++){
        preStats.push_back(configs[t]->getPreStats1());
        postStats.push_back(configs[t]->getPostStats1());
        filterResults.push_back(configs[t]->getFilterResult());
    }
    Stats* finalPreStats = Stats::merge(preStats);
    Stats* finalPostStats = Stats::merge(postStats);
    FilterResult* finalFilterResult = FilterResult::merge(filterResults);

    // read filter results to the first thread's
    for(int t=1; t<mOptions->thread; t++){
        preStats.push_back(configs[t]->getPreStats1());
        postStats.push_back(configs[t]->getPostStats1());
    }

    cerr << "Read1 before filtering:"<<endl;
    finalPreStats->print();
    cerr << endl;
    cerr << "Read1 after filtering:"<<endl;
    finalPostStats->print();

    cerr << endl;
    cerr << "Filtering result:"<<endl;
    finalFilterResult->print();

    double dupRate = 0.0;
    if(mOptions->duplicate.enabled) {
        dupRate = mDuplicate->getDupRate();
        cerr << endl;
        cerr << "Duplication rate (may be overestimated since this is SE data): " << dupRate * 100.0 << "%" << endl;
    }

    // make JSON report
    JsonReporter jr(mOptions);
    jr.setDup(dupRate);
    jr.report(finalFilterResult, finalPreStats, finalPostStats);

    // make HTML report
    HtmlReporter hr(mOptions);
    hr.setDup(dupRate);
    hr.report(finalFilterResult, finalPreStats, finalPostStats);

    // clean up
    for(int t=0; t<mOptions->thread; t++){
        delete threads[t];
        threads[t] = NULL;
        delete configs[t];
        configs[t] = NULL;
    }

    delete finalPreStats;
    delete finalPostStats;
    delete finalFilterResult;

    delete[] threads;
    delete[] configs;

    if(leftWriterThread)
        delete leftWriterThread;
    if(failedWriterThread)
        delete failedWriterThread;

    if(!mOptions->split.enabled)
        closeOutput();

    return true;
}

RawChunk* SingleEndProcessor::acquireChunk() {
    {
        std::lock_guard<std::mutex> lk(mChunkPoolMtx);
        if (!mFreeChunks.empty()) {
            RawChunk* c = mFreeChunks.back();
            mFreeChunks.pop_back();
            c->reset();
            return c;
        }
    }
    return new RawChunk();
}

void SingleEndProcessor::releaseChunk(RawChunk* chunk) {
    if (chunk == NULL) return;
    static const size_t kMaxPooledChunkCap = 4u * 1024u * 1024u;
    size_t maxPoolSize = static_cast<size_t>(mPackInMemLimit + mNumWorkers + 2);
    {
        std::lock_guard<std::mutex> lk(mChunkPoolMtx);
        if (chunk->cap <= kMaxPooledChunkCap && mFreeChunks.size() < maxPoolSize) {
            chunk->reset();
            mFreeChunks.push_back(chunk);
            return;
        }
    }
    delete chunk;
}

bool SingleEndProcessor::processSingleEnd(RawChunk* chunk, ThreadConfig* config, WorkerScratch& scratch){
    // build output on stack strings, move to heap only when handing off to writers
    string outstr, failedOut;
    outstr.reserve(chunk->count * 320);
    int tid = config->getThreadId();

    scratch.spans.clear();
    const char* ptr = chunk->data;
    const char* end = chunk->data + chunk->size;
    for (int p = 0; p < chunk->count && ptr < end; ++p) {
        RecordSpan sp;
        if (!parseRecordSpan(ptr, end, sp)) break;
        scratch.spans.push_back(sp);
    }

    int nReads = static_cast<int>(scratch.spans.size());
    int readPassed = 0;
    Read* or1 = &scratch.workerRead;
    for(int p = 0; p < nReads; p++){
        const RecordSpan& sp = scratch.spans[p];
        or1->mName->assign(sp.namePtr, static_cast<size_t>(sp.nameLen));
        or1->mSeq->assign(sp.seqPtr, static_cast<size_t>(sp.seqLen));
        or1->mStrand->assign(sp.strandPtr, static_cast<size_t>(sp.strandLen));
        or1->mQuality->assign(sp.qualPtr, static_cast<size_t>(sp.qualLen));
        if(mOptions->phred64) {
            or1->convertPhred64To33();
        }

        // stats the original read before trimming
        config->getPreStats1()->statRead(or1);

        // handling the duplication profiling
        bool dedupOut = false;
        if(mDuplicate) {
            bool isDup = mDuplicate->checkRead(or1);
            if(mOptions->duplicate.dedup && isDup)
                dedupOut = true;
        }

        // filter by index
        if(mOptions->indexFilter.enabled && mFilter->filterByIndex(or1)) {
            continue;
        }

        // fix MGI
        if(mOptions->fixMGI) {
            or1->fixMGI();
        }

        // umi processing
        if(mOptions->umi.enabled)
            mUmiProcessor->process(or1);

        int frontTrimmed = 0;
        // trim in head and tail, and apply quality cut in sliding window
        Read* r1 = mFilter->trimAndCut(or1, mOptions->trim.front1, mOptions->trim.tail1, frontTrimmed);

        if(r1 != NULL) {
            if(mOptions->polyGTrim.enabled)
                PolyX::trimPolyG(r1, config->getFilterResult(), mOptions->polyGTrim.minLen);
        }

        bool isAdapterDimer = false;
        if(r1 != NULL && mOptions->adapter.enabled){
            bool trimmed = false;
            if(mOptions->adapter.hasSeqR1)
                trimmed = AdapterTrimmer::trimBySequence(r1, config->getFilterResult(), mOptions->adapter.sequence, false);
            if(mOptions->adapter.hasFasta) {
                trimmed |= AdapterTrimmer::trimByMultiSequences(r1, config->getFilterResult(), mOptions->adapter.seqsInFasta, false);
            }

            if(trimmed )
                config->getFilterResult()->incTrimmedAdapterRead(1);

            // Check for adapter dimer: read shorter than threshold after adapter trimming
            // AND adapter was detected (requires evidence)
            if(r1 != NULL && trimmed && r1->length() <= mOptions->adapter.dimerMaxLen) {
                isAdapterDimer = true;
            }
        }

        if(r1 != NULL) {
            if(mOptions->polyXTrim.enabled)
                PolyX::trimPolyX(r1, config->getFilterResult(), mOptions->polyXTrim.minLen);
        }

        if(r1 != NULL) {
            if( mOptions->trim.maxLen1 > 0 && mOptions->trim.maxLen1 < r1->length())
                r1->resize(mOptions->trim.maxLen1);
        }

        int result = mFilter->passFilter(r1);

        if(isAdapterDimer)
            result = FAIL_ADAPTER_DIMER;

        // a read that would pass but is dropped by --dedup is a duplicate, not a passed read
        if(dedupOut && result == PASS_FILTER)
            result = FAIL_DUPLICATE;

        config->addFilterResult(result, 1);

        if(!dedupOut) {
            if( r1 != NULL &&  result == PASS_FILTER) {
                r1->appendToString(&outstr);

                // stats the read after filtering
                config->getPostStats1()->statRead(r1);
                readPassed++;
            } else if(mFailedWriter) {
                or1->appendToStringWithTag(&failedOut, FAILED_TYPES[result]);
            }
        }

        // if no trimming applied, r1 should be identical to or1
        if(r1 != or1 && r1 != NULL)
            delete r1;
    }

    int processedCount = chunk->count;
    releaseChunk(chunk);

    if(mOptions->split.enabled) {
        // split output by each worker thread
        if(!mOptions->out1.empty())
            config->getWriter1()->writeString(outstr);
    }

    if(mLeftWriter) {
        mLeftWriter->input(tid, new string(std::move(outstr)));
    }
    if(mFailedWriter) {
        mFailedWriter->input(tid, new string(std::move(failedOut)));
    }

    if(mOptions->split.byFileLines)
        config->markProcessed(readPassed);
    else
        config->markProcessed(processedCount);

    mPackProcessedCounter.fetch_add(1, std::memory_order_seq_cst);
    if(mReaderWaiting.load(std::memory_order_seq_cst)) {
        std::lock_guard<std::mutex> lk(mBackpressureMtx);
        mBackpressureCV.notify_one();
    }

    return true;
}

void SingleEndProcessor::readerTask()
{
    if(mOptions->verbose)
        loginfo("start to load data");
    long lastReported = 0;
    long readNum = 0;
    int cpus = std::thread::hardware_concurrency();
    int bgzfBudget = std::max(1, ((int)cpus - mOptions->thread - 3) / 1);  // -workers -reader -writer
    FastqReader reader(mOptions->in1, true, mOptions->phred64, bgzfBudget);

    while(true){
        RawChunk* chunk = acquireChunk();
        int maxReads = PACK_SIZE;
        bool reachedLimit = false;
        if(mOptions->readsToProcess > 0) {
            long rem = mOptions->readsToProcess - readNum;
            if(rem <= 0) reachedLimit = true;
            else if(rem < PACK_SIZE) maxReads = static_cast<int>(rem);
        }

        bool full = !reachedLimit && reader.readRawChunk(chunk, maxReads);
        int targetTid = static_cast<int>(mPackReadCounter % static_cast<size_t>(mOptions->thread));
        int chunkCount = chunk->count;
        mChunkLists[targetTid]->produce(chunk);
        mPackReadCounter++;
        if(mWorkerWakes[targetTid].waiting.load(std::memory_order_seq_cst)) {
            std::lock_guard<std::mutex> lk(mWorkerWakes[targetTid].mtx);
            mWorkerWakes[targetTid].cv.notify_one();
        }

        readNum += chunkCount;
        if(mOptions->verbose && readNum >= lastReported + 1000000) {
            lastReported = readNum;
            loginfo("loaded " + to_string(lastReported / 1000000) + "M reads");
        }
        if(reachedLimit || !full) break;

        if(static_cast<long>(mPackReadCounter) -
               mPackProcessedCounter.load(std::memory_order_acquire) > mPackInMemLimit) {
            std::unique_lock<std::mutex> lk(mBackpressureMtx);
            mReaderWaiting.store(true, std::memory_order_seq_cst);
            mBackpressureCV.wait(lk, [&]() {
                return static_cast<long>(mPackReadCounter) -
                       mPackProcessedCounter.load(std::memory_order_seq_cst) <= mPackInMemLimit;
            });
            mReaderWaiting.store(false, std::memory_order_relaxed);
        }

        if(readNum > 0 && readNum % (PACK_SIZE * mPackInMemLimit) == 0 && mLeftWriter) {
            std::unique_lock<std::mutex> lk(mBackpressureMtx);
            while(mLeftWriter->bufferLength() > mPackInMemLimit) {
                mBackpressureCV.wait_for(lk, std::chrono::milliseconds(1));
            }
        }
    }

    for(int t = 0; t < mOptions->thread; t++) {
        std::lock_guard<std::mutex> lk(mWorkerWakes[t].mtx);
        mChunkLists[t]->setProducerFinished();
        mWorkerWakes[t].cv.notify_one();
    }

    mReaderFinished.store(true, std::memory_order_release);
    if(mOptions->verbose) {
        loginfo("Loading completed with " + to_string(mPackReadCounter) + " packs");
    }
}

void SingleEndProcessor::processorTask(ThreadConfig* config)
{
    int tid = config->getThreadId();
    BoundedSpscRing<RawChunk*>* input = mChunkLists[tid];
    WorkerWake& wake = mWorkerWakes[tid];
    WorkerScratch scratch;

    while(true) {
        if(config->canBeStopped()) break;
        while(input->canBeConsumed()) {
            processSingleEnd(input->consume(), config, scratch);
        }
        if(input->isProducerFinished()) {
            if(!input->canBeConsumed()) {
                if(mOptions->verbose)
                    loginfo("thread " + to_string(tid + 1) + " data processing completed");
                break;
            }
        } else {
            std::unique_lock<std::mutex> lk(wake.mtx);
            wake.waiting.store(true, std::memory_order_seq_cst);
            wake.cv.wait(lk, [&]() {
                return input->canBeConsumedSeqCst() || input->isProducerFinishedSeqCst();
            });
            wake.waiting.store(false, std::memory_order_relaxed);
        }
    }

    if(mFinishedThreads.fetch_add(1, std::memory_order_release) + 1 == mOptions->thread) {
        if(mLeftWriter)
            mLeftWriter->setInputCompleted();
        if(mFailedWriter)
            mFailedWriter->setInputCompleted();
    }

    if(mOptions->verbose) {
        loginfo("thread " + to_string(tid + 1) + " finished");
    }
}

void SingleEndProcessor::writerTask(WriterThread* config)
{
    while(true) {
        if(config->isCompleted()){
            // last check for possible threading related issue
            config->output();
            break;
        }
        config->output();
    }

    if(mOptions->verbose) {
        string msg = config->getFilename() + " writer finished";
        loginfo(msg);
    }
}
