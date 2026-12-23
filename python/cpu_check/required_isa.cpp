// We compile this file with the same SIMD flags as ipc_toolkit, so the
// compiler's predefined macros below name the instruction sets the ipctk
// extension may use. It holds only constant data and no code, so loading it is
// safe on any CPU. Keep the names in sync with FEATURES in cpu_check.cpp.

namespace ipctk_cpu_check {

extern const char* const REQUIRED_ISA[];

const char* const REQUIRED_ISA[] = {
#ifdef __SSE3__
    "sse3",
#endif
#ifdef __SSSE3__
    "ssse3",
#endif
#ifdef __SSE4_1__
    "sse4.1",
#endif
#ifdef __SSE4_2__
    "sse4.2",
#endif
#ifdef __POPCNT__
    "popcnt",
#endif
#ifdef __PCLMUL__
    "pclmul",
#endif
#ifdef __AES__
    "aes",
#endif
#ifdef __MOVBE__
    "movbe",
#endif
#ifdef __XSAVE__
    "xsave",
#endif
#ifdef __RDRND__
    "rdrnd",
#endif
#ifdef __RDSEED__
    "rdseed",
#endif
#ifdef __ADX__
    "adx",
#endif
#ifdef __SHA__
    "sha",
#endif
#ifdef __AVX__
    "avx",
#endif
#ifdef __F16C__
    "f16c",
#endif
#ifdef __AVX2__
    "avx2",
#endif
// MSVC defines no macros for FMA, BMI, or LZCNT, but may emit them under
// /arch:AVX2. We require them there, which costs nothing because every CPU
// with AVX2 also has them.
#if defined(__FMA__) || (defined(_MSC_VER) && defined(__AVX2__))
    "fma",
#endif
#if defined(__BMI__) || (defined(_MSC_VER) && defined(__AVX2__))
    "bmi",
#endif
#if defined(__BMI2__) || (defined(_MSC_VER) && defined(__AVX2__))
    "bmi2",
#endif
#if defined(__LZCNT__) || (defined(_MSC_VER) && defined(__AVX2__))
    "lzcnt",
#endif
#ifdef __GFNI__
    "gfni",
#endif
#ifdef __VAES__
    "vaes",
#endif
#ifdef __VPCLMULQDQ__
    "vpclmulqdq",
#endif
#ifdef __AVXVNNI__
    "avxvnni",
#endif
#ifdef __AVX512F__
    "avx512f",
#endif
#ifdef __AVX512CD__
    "avx512cd",
#endif
#ifdef __AVX512DQ__
    "avx512dq",
#endif
#ifdef __AVX512BW__
    "avx512bw",
#endif
#ifdef __AVX512VL__
    "avx512vl",
#endif
#ifdef __AVX512IFMA__
    "avx512ifma",
#endif
#ifdef __AVX512VBMI__
    "avx512vbmi",
#endif
#ifdef __AVX512VBMI2__
    "avx512vbmi2",
#endif
#ifdef __AVX512VNNI__
    "avx512vnni",
#endif
#ifdef __AVX512BITALG__
    "avx512bitalg",
#endif
#ifdef __AVX512VPOPCNTDQ__
    "avx512vpopcntdq",
#endif
#ifdef __AVX512BF16__
    "avx512bf16",
#endif
#ifdef __AVX512FP16__
    "avx512fp16",
#endif
    nullptr,
};

} // namespace ipctk_cpu_check
