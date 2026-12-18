#ifndef MATRIXCORR_BLAS_THREAD_GUARD_H
#define MATRIXCORR_BLAS_THREAD_GUARD_H

#include <cctype>
#include <cstdlib>

#ifdef _OPENMP
#if defined(__unix__) || defined(__APPLE__)
#include <dlfcn.h>
#endif
#endif

namespace matrixCorr_detail {
namespace blas_guard {

inline bool env_flag_true(const char* key) {
  const char* val = std::getenv(key);
  if (!val) return false;
  if (!*val) return true;
  const char c0 = static_cast<char>(std::tolower(static_cast<unsigned char>(val[0])));
  return (c0 == '1' || c0 == 't' || c0 == 'y');
}

#if defined(_OPENMP) && (defined(__unix__) || defined(__APPLE__))
inline void* safe_dlsym(const char* symbol) {
  dlerror();
  void* ptr = dlsym(RTLD_DEFAULT, symbol);
  const char* err = dlerror();
  return (err == nullptr) ? ptr : nullptr;
}
#endif

// Limits OpenBLAS and MKL to one thread while the guard lives, so that BLAS
// calls made from inside an OpenMP region do not start threads of their own.
// Libraries that are not loaded are left alone.
struct BLASThreadGuard {
  int saved_openblas = -1;
  int saved_mkl      = -1;
  bool active        = false;
  using OB_get_t = int  (*)();
  using OB_set_t = void (*)(int);
  using MKL_get_t = int  (*)();
  using MKL_set_t = void (*)(int);
  using MKL_dyn_t = void (*)(int);
  OB_get_t  ob_get  = nullptr;
  OB_set_t  ob_set  = nullptr;
  OB_set_t  ob_set_local = nullptr;
  MKL_get_t mkl_get = nullptr;
  MKL_set_t mkl_set_local = nullptr;
  MKL_dyn_t mkl_set_dynamic = nullptr;

  // set_env also caps Apple Accelerate through its environment variables,
  // which persist for the rest of the session.
  explicit BLASThreadGuard(int one = 1, bool enable = true, bool set_env = true)
    : active(enable) {
    if (!active) return;
#if defined(__APPLE__)
    if (set_env) {
      setenv("VECLIB_MAXIMUM_THREADS", "1", 1);
      setenv("ACCELERATE_MAX_THREADS", "1", 1);
    }
#else
    (void)set_env;
#endif
#if defined(_OPENMP) && (defined(__unix__) || defined(__APPLE__))
    ob_get       = reinterpret_cast<OB_get_t>( safe_dlsym("openblas_get_num_threads") );
    ob_set       = reinterpret_cast<OB_set_t>( safe_dlsym("openblas_set_num_threads") );
    ob_set_local = reinterpret_cast<OB_set_t>( safe_dlsym("openblas_set_num_threads_local") );
    mkl_get = reinterpret_cast<MKL_get_t>( safe_dlsym("mkl_get_max_threads") );
    if (!mkl_get)
      mkl_get = reinterpret_cast<MKL_get_t>( safe_dlsym("MKL_Get_Max_Threads") );
    mkl_set_local = reinterpret_cast<MKL_set_t>( safe_dlsym("mkl_set_num_threads_local") );
    if (!mkl_set_local)
      mkl_set_local = reinterpret_cast<MKL_set_t>( safe_dlsym("MKL_Set_Num_Threads_Local") );
    mkl_set_dynamic = reinterpret_cast<MKL_dyn_t>( safe_dlsym("mkl_set_dynamic") );
#endif
    if (ob_get)   saved_openblas = ob_get();
    if (mkl_get)  saved_mkl      = mkl_get();
    if (ob_set_local)      ob_set_local(one);
    else if (ob_set)       ob_set(one);
    if (mkl_set_local)     mkl_set_local(one);
    if (mkl_set_dynamic)   mkl_set_dynamic(0);
  }
  ~BLASThreadGuard() {
    if (!active) return;
    if (saved_openblas > 0) {
      if (ob_set_local) ob_set_local(saved_openblas);
      else if (ob_set)  ob_set(saved_openblas);
    }
    if (saved_mkl > 0 && mkl_set_local) mkl_set_local(saved_mkl);
    if (mkl_set_dynamic) mkl_set_dynamic(1);
  }
};

inline bool guard_disabled() {
  return env_flag_true("MATRIXCORR_DISABLE_BLAS_GUARD");
}

inline bool scan_guard_enabled() {
  return env_flag_true("MATRIXCORR_ENABLE_BLAS_GUARD") && !guard_disabled();
}

} // namespace blas_guard
} // namespace matrixCorr_detail

#endif // MATRIXCORR_BLAS_THREAD_GUARD_H
