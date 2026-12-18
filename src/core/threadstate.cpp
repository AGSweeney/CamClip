// CamClip v1. SPDX-License-Identifier: MIT
//
// The thread-exit hook of the per-thread state (threadstate.h).
//
// One key of the thread library serves the process. Its value on a thread is the head of the
// list of that thread's objects; when the thread ends, the thread library calls the key's
// destructor with that head as its argument, and the destructor destroys the objects. The
// destructor reads no thread_local (under MinGW's emulated TLS the thread's thread_local storage
// may already be gone then) and sets no key value.
//
// POSIX threads where <pthread.h> exists (Linux, macOS, MinGW-w64 with winpthreads, which also
// runs the destructors of threads made by CreateThread); otherwise, on Windows, a fibre-local
// slot of FlsAlloc, whose callback Windows calls with the slot's value when the thread ends.

#include "core/threadstate.h"

#include <atomic>
#include <new>

#if defined(__has_include)
#if __has_include(<pthread.h>) && !defined(CAMCLIP_THREAD_EXIT_FLS)
#define CAMCLIP_THREAD_EXIT_PTHREAD 1
#endif
#endif

#if defined(CAMCLIP_THREAD_EXIT_PTHREAD)
#include <pthread.h>
#elif defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#error "CamClip needs <pthread.h> or Windows for the thread-exit hook of its per-thread state"
#endif

namespace camclip {
namespace detail {

namespace {

struct ExitNode {
    void* object;
    void (*destroy)(void*);
    ExitNode* next;
};

std::atomic<long> g_live{0};

void destroyList(void* head)
{
    ExitNode* n = static_cast<ExitNode*>(head);
    while (n != nullptr) {
        ExitNode* next = n->next;
        n->destroy(n->object);
        delete n;
        g_live.fetch_sub(1, std::memory_order_relaxed);
        n = next;
    }
}

#if defined(CAMCLIP_THREAD_EXIT_PTHREAD)

void camclipThreadExit(void* head) { destroyList(head); }

// Trivially destructible: nothing of it runs at the end of the process.
struct ExitKey {
    pthread_key_t key;
    bool ok;
};

ExitKey makeKey()
{
    ExitKey k{};
    k.ok = pthread_key_create(&k.key, camclipThreadExit) == 0;
    return k;
}

const ExitKey& exitKey()
{
    static const ExitKey k = makeKey();   // made once, thread-safe (C++11 static initialisation)
    return k;
}

void* headOf(const ExitKey& k) { return pthread_getspecific(k.key); }
bool setHead(const ExitKey& k, void* head) { return pthread_setspecific(k.key, head) == 0; }

#else

void WINAPI camclipThreadExit(void* head) { destroyList(head); }

struct ExitKey {
    DWORD key;
    bool ok;
};

ExitKey makeKey()
{
    ExitKey k{};
    k.key = FlsAlloc(camclipThreadExit);
    k.ok = k.key != FLS_OUT_OF_INDEXES;
    return k;
}

const ExitKey& exitKey()
{
    static const ExitKey k = makeKey();
    return k;
}

void* headOf(const ExitKey& k) { return FlsGetValue(k.key); }
bool setHead(const ExitKey& k, void* head) { return FlsSetValue(k.key, head) != 0; }

#endif

} // namespace

void destroyAtThreadExit(void* object, void (*destroy)(void*))
{
    const ExitKey& k = exitKey();
    if (!k.ok)
        throw std::bad_alloc();
    ExitNode* n = new ExitNode{object, destroy, static_cast<ExitNode*>(headOf(k))};
    if (!setHead(k, n)) {
        delete n;
        throw std::bad_alloc();
    }
    g_live.fetch_add(1, std::memory_order_relaxed);
}

long liveThreadObjects() { return g_live.load(std::memory_order_relaxed); }

} // namespace detail
} // namespace camclip
