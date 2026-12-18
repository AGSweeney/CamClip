// CamClip v1. SPDX-License-Identifier: MIT
//
// The per-thread state of the library (workspaces, scratch, the word pool of the kernel, test
// switches): one object of each kind per thread, made on the thread's first use, kept with its
// capacity between calls, and freed when the thread ends.
//
// The object is reached through a thread_local pointer, which has no destructor, and is freed by
// a hook of the thread library: a key of pthread_key_create whose destructor is given the
// thread's list of objects as its argument. A thread_local object with a destructor is not
// used anywhere in the library: under MinGW's emulated TLS (GCC 13) the storage of a thread's
// thread_locals is freed before the destructors of its thread_local objects run, and the first
// thread that ends after using such an object corrupts the heap. The hook reads no thread_local
// and runs no code of the library but the destructors of the objects, which free memory only.
//
// The pointer is read once per call of perThread<T>(), not on every access
// (each read of a thread_local takes a lock under MinGW's emulated TLS): the hot paths
// keep their one read. The rule is checked by t_threads (T1): every thread_local in src/ is a
// pointer or a scalar.
#pragma once

#include <memory>

namespace camclip {
namespace detail {

// Calls destroy(object) when the calling thread ends (not at the end of the process for a
// thread that is still running then, such as the main thread: its memory goes with the
// process). Objects of one thread are destroyed in the reverse order of their registration.
// Throws std::bad_alloc if the list node cannot be allocated or the thread library has no key
// left (one key serves the whole process); object is then not registered.
void destroyAtThreadExit(void* object, void (*destroy)(void*));

// The number of objects registered by destroyAtThreadExit and not yet destroyed, over all
// threads (for the tests: after threads have ended, only the objects of threads still running
// are left).
long liveThreadObjects();

template <class T> T* makeThreadObject()
{
    std::unique_ptr<T> object(new T());
    destroyAtThreadExit(object.get(), [](void* p) { delete static_cast<T*>(p); });
    return object.release();
}

// The calling thread's object of type T, value-initialised on first use.
template <class T> T& perThread()
{
    thread_local T* object = nullptr;
    T* p = object;
    if (p != nullptr)
        return *p;
    p = makeThreadObject<T>();
    object = p;
    return *p;
}

} // namespace detail
} // namespace camclip
