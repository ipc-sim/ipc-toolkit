// Reports which instruction sets the ipctk extension was compiled for that this
// CPU lacks. We compile this module for the baseline ISA, so it loads on any
// CPU and lets ipctk raise an ImportError where the extension itself would
// crash with SIGILL.

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__)                \
    || defined(_M_IX86)
#define IPCTK_CPU_CHECK_X86
#ifdef _MSC_VER
#include <intrin.h>
#else
#include <cpuid.h>
#endif
#endif

namespace ipctk_cpu_check {
extern const char* const REQUIRED_ISA[];
} // namespace ipctk_cpu_check

namespace {

std::vector<std::string> required_features()
{
    std::vector<std::string> features;
    for (const char* const* name = ipctk_cpu_check::REQUIRED_ISA;
         *name != nullptr; ++name) {
        features.emplace_back(*name);
    }
    return features;
}

#ifdef IPCTK_CPU_CHECK_X86

enum class Register : uint8_t { EAX, EBX, ECX, EDX };

// The register state the OS must save on context switches for the feature's
// instructions to be usable.
enum class OSState : uint8_t { NONE, YMM, ZMM };

struct Feature {
    const char* name;
    uint32_t leaf;
    uint32_t subleaf;
    Register reg;
    uint8_t bit;
    OSState os_state;
};

constexpr Feature FEATURES[] = {
    { "sse3", 1, 0, Register::ECX, 0, OSState::NONE },
    { "pclmul", 1, 0, Register::ECX, 1, OSState::NONE },
    { "ssse3", 1, 0, Register::ECX, 9, OSState::NONE },
    { "fma", 1, 0, Register::ECX, 12, OSState::YMM },
    { "sse4.1", 1, 0, Register::ECX, 19, OSState::NONE },
    { "sse4.2", 1, 0, Register::ECX, 20, OSState::NONE },
    { "movbe", 1, 0, Register::ECX, 22, OSState::NONE },
    { "popcnt", 1, 0, Register::ECX, 23, OSState::NONE },
    { "aes", 1, 0, Register::ECX, 25, OSState::NONE },
    { "xsave", 1, 0, Register::ECX, 26, OSState::NONE },
    { "avx", 1, 0, Register::ECX, 28, OSState::YMM },
    { "f16c", 1, 0, Register::ECX, 29, OSState::YMM },
    { "rdrnd", 1, 0, Register::ECX, 30, OSState::NONE },
    { "bmi", 7, 0, Register::EBX, 3, OSState::NONE },
    { "avx2", 7, 0, Register::EBX, 5, OSState::YMM },
    { "bmi2", 7, 0, Register::EBX, 8, OSState::NONE },
    { "avx512f", 7, 0, Register::EBX, 16, OSState::ZMM },
    { "avx512dq", 7, 0, Register::EBX, 17, OSState::ZMM },
    { "rdseed", 7, 0, Register::EBX, 18, OSState::NONE },
    { "adx", 7, 0, Register::EBX, 19, OSState::NONE },
    { "avx512ifma", 7, 0, Register::EBX, 21, OSState::ZMM },
    { "avx512cd", 7, 0, Register::EBX, 28, OSState::ZMM },
    { "sha", 7, 0, Register::EBX, 29, OSState::NONE },
    { "avx512bw", 7, 0, Register::EBX, 30, OSState::ZMM },
    { "avx512vl", 7, 0, Register::EBX, 31, OSState::ZMM },
    { "avx512vbmi", 7, 0, Register::ECX, 1, OSState::ZMM },
    { "avx512vbmi2", 7, 0, Register::ECX, 6, OSState::ZMM },
    { "gfni", 7, 0, Register::ECX, 8, OSState::NONE },
    { "vaes", 7, 0, Register::ECX, 9, OSState::YMM },
    { "vpclmulqdq", 7, 0, Register::ECX, 10, OSState::YMM },
    { "avx512vnni", 7, 0, Register::ECX, 11, OSState::ZMM },
    { "avx512bitalg", 7, 0, Register::ECX, 12, OSState::ZMM },
    { "avx512vpopcntdq", 7, 0, Register::ECX, 14, OSState::ZMM },
    { "avx512fp16", 7, 0, Register::EDX, 23, OSState::ZMM },
    { "avxvnni", 7, 1, Register::EAX, 4, OSState::YMM },
    { "avx512bf16", 7, 1, Register::EAX, 5, OSState::ZMM },
    { "lzcnt", 0x80000001, 0, Register::ECX, 5, OSState::NONE },
};

struct CPUID {
    uint32_t regs[4] = { 0, 0, 0, 0 };

    uint32_t operator[](Register r) const { return regs[size_t(r)]; }
};

CPUID cpuid(uint32_t leaf, uint32_t subleaf)
{
    CPUID r;
#ifdef _MSC_VER
    int regs[4];
    __cpuidex(regs, int(leaf), int(subleaf));
    std::memcpy(r.regs, regs, sizeof(regs));
#else
    __cpuid_count(leaf, subleaf, r.regs[0], r.regs[1], r.regs[2], r.regs[3]);
#endif
    return r;
}

uint64_t xgetbv0()
{
#ifdef _MSC_VER
    return _xgetbv(0);
#else
    // We use inline assembly because the _xgetbv intrinsic needs -mxsave,
    // which this baseline-compiled file must not assume.
    uint32_t lo, hi;
    __asm__ volatile("xgetbv" : "=a"(lo), "=d"(hi) : "c"(0));
    return (uint64_t(hi) << 32) | lo;
#endif
}

class CPU {
public:
    CPU()
    {
        max_leaf = cpuid(0, 0)[Register::EAX];
        max_extended_leaf = cpuid(0x80000000, 0)[Register::EAX];
        if (max_leaf >= 7) {
            max_leaf_7_subleaf = cpuid(7, 0)[Register::EAX];
        }

        // The OS must enable the YMM/ZMM register state in XCR0, or the AVX
        // instructions fault even on a CPU that has them.
        constexpr uint32_t OSXSAVE = 1u << 27;
        if (max_leaf >= 1 && (cpuid(1, 0)[Register::ECX] & OSXSAVE)) {
            const uint64_t xcr0 = xgetbv0();
            os_saves_ymm = (xcr0 & 0x6) == 0x6;
#ifdef __APPLE__
            // macOS enables the AVX-512 state lazily, on a thread's first
            // AVX-512 instruction, so XCR0 doesn't report it up front.
            os_saves_zmm = os_saves_ymm;
#else
            os_saves_zmm = os_saves_ymm && (xcr0 & 0xE0) == 0xE0;
#endif
        }
    }

    bool supports(const Feature& f) const
    {
        const bool extended = f.leaf >= 0x80000000;
        if (extended ? f.leaf > max_extended_leaf : f.leaf > max_leaf) {
            return false;
        }
        if (f.leaf == 7 && f.subleaf > max_leaf_7_subleaf) {
            return false;
        }
        if ((f.os_state == OSState::YMM && !os_saves_ymm)
            || (f.os_state == OSState::ZMM && !os_saves_zmm)) {
            return false;
        }
        return (cpuid(f.leaf, f.subleaf)[f.reg] >> f.bit) & 1;
    }

private:
    uint32_t max_leaf = 0;
    uint32_t max_extended_leaf = 0;
    uint32_t max_leaf_7_subleaf = 0;
    bool os_saves_ymm = false;
    bool os_saves_zmm = false;
};

std::vector<std::string> missing_features()
{
    const CPU cpu;
    std::vector<std::string> missing;
    for (const std::string& name : required_features()) {
        const Feature* feature = nullptr;
        for (const Feature& f : FEATURES) {
            if (name == f.name) {
                feature = &f;
                break;
            }
        }
        if (feature == nullptr) {
            throw std::logic_error(
                "ipctk's CPU check does not know the instruction set '" + name
                + "'. Add it to FEATURES in cpu_check.cpp.");
        }
        if (!cpu.supports(*feature)) {
            missing.push_back(name);
        }
    }
    return missing;
}

#else

// REQUIRED_ISA only names x86 instruction sets, so elsewhere it is empty.
std::vector<std::string> missing_features() { return {}; }

#endif

} // namespace

PYBIND11_MODULE(_cpu_check, m)
{
    m.doc() = "Checks that this CPU can run the ipctk extension.";

    m.def(
        "required_features", &required_features,
        "The instruction sets the ipctk extension was compiled to use.");

    m.def(
        "missing_features", &missing_features,
        "The instruction sets the ipctk extension was compiled to use that "
        "this CPU (or its OS) does not support.");
}
