#pragma once

#ifdef _OPENMP
#include <omp.h>
#else
inline int omp_get_max_threads() { return 1; }
inline int omp_get_thread_num() { return 0; }
inline void omp_set_num_threads(int) {}
inline void omp_set_dynamic(int) {}
inline void omp_set_max_active_levels(int) {}
inline void omp_set_nested(int) {}
#endif

// A buffer that each thread keeps between calls. MinGW frees thread-local memory
// before it runs the destructor of an object stored there, which can crash R on
// Windows when a worker thread ends. The buffer therefore stays behind a plain
// pointer on that compiler and is not destroyed.
#ifdef __MINGW32__
#define MC_THREAD_BUFFER(type, name)                          \
  static thread_local type* const name##_buffer = new type(); \
  type& name = *name##_buffer
#else
#define MC_THREAD_BUFFER(type, name) static thread_local type name
#endif
