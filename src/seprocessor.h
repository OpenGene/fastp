#ifndef SE_PROCESSOR_H
#define SE_PROCESSOR_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <vector>
#include <atomic>
#include "read.h"
#include "fastqreader.h"
#include <cstdlib>
#include <condition_variable>
#include <mutex>
#include <thread>
#include "options.h"
#include "threadconfig.h"
#include "filter.h"
#include "umiprocessor.h"
#include "writerthread.h"
#include "duplicate.h"

using namespace std;

typedef struct ReadRepository ReadRepository;

struct WorkerScratch;

// Zero-lag bounded SPSC ring with cache-line padding (C++11 portable).
template <typename T>
class BoundedSpscRing {
public:
    explicit BoundedSpscRing(size_t minCap) {
        size_t cap = 16;
        while (cap < minCap) cap <<= 1;
        mMask = cap - 1;
        mBuf = new T[cap];
        mConsumer.head.store(0, std::memory_order_relaxed);
        mProducer.tail.store(0, std::memory_order_relaxed);
        mProducer.finished.store(false, std::memory_order_relaxed);
    }
    ~BoundedSpscRing() { delete[] mBuf; }

    inline bool canBeConsumed() const {
        return mConsumer.head.load(std::memory_order_relaxed) !=
               mProducer.tail.load(std::memory_order_acquire);
    }
    inline bool canBeConsumedSeqCst() const {
        return mConsumer.head.load(std::memory_order_relaxed) !=
               mProducer.tail.load(std::memory_order_seq_cst);
    }
    inline void produce(T val) {
        size_t t = mProducer.tail.load(std::memory_order_relaxed);
        mBuf[t & mMask] = val;
        mProducer.tail.store(t + 1, std::memory_order_seq_cst);
    }
    inline T consume() {
        size_t h = mConsumer.head.load(std::memory_order_relaxed);
        T val = mBuf[h & mMask];
        mConsumer.head.store(h + 1, std::memory_order_release);
        return val;
    }
    inline void setProducerFinished() { mProducer.finished.store(true, std::memory_order_seq_cst); }
    inline bool isProducerFinished() const { return mProducer.finished.load(std::memory_order_acquire); }
    inline bool isProducerFinishedSeqCst() const { return mProducer.finished.load(std::memory_order_seq_cst); }

private:
    BoundedSpscRing(const BoundedSpscRing&);
    BoundedSpscRing& operator=(const BoundedSpscRing&);
    struct ConsumerLine { std::atomic<size_t> head; char pad[64]; };
    struct ProducerLine { std::atomic<size_t> tail; std::atomic<bool> finished; char pad[64]; };
    T* mBuf;
    size_t mMask;
    ConsumerLine mConsumer;
    ProducerLine mProducer;
};

struct WorkerWake {
    std::mutex mtx;
    std::condition_variable cv;
    std::atomic<bool> waiting;
    char pad[64];
    WorkerWake() : waiting(false) {}
};

class SingleEndProcessor{
public:
    SingleEndProcessor(Options* opt);
    ~SingleEndProcessor();
    bool process();

private:
    bool processSingleEnd(RawChunk* chunk, ThreadConfig* config, WorkerScratch& scratch);
    void readerTask();
    void processorTask(ThreadConfig* config);
    void initConfig(ThreadConfig* config);
    void initOutput();
    void closeOutput();
    void writerTask(WriterThread* config);
    RawChunk* acquireChunk();
    void releaseChunk(RawChunk* chunk);

private:
    Options* mOptions;
    atomic_bool mReaderFinished;
    alignas(128) atomic_int mFinishedThreads;
    Filter* mFilter;
    UmiProcessor* mUmiProcessor;
    WriterThread* mLeftWriter;
    WriterThread* mFailedWriter;
    Duplicate* mDuplicate;
    BoundedSpscRing<RawChunk*>** mChunkLists;
    WorkerWake* mWorkerWakes;
    int mNumWorkers;
    size_t mPackReadCounter;
    alignas(128) atomic_long mPackProcessedCounter;
    long mPackInMemLimit;
    std::mutex mBackpressureMtx;
    std::condition_variable mBackpressureCV;
    std::atomic<bool> mReaderWaiting;
    std::mutex mChunkPoolMtx;
    std::vector<RawChunk*> mFreeChunks;
};


#endif