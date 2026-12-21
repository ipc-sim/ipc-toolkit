#include <common.hpp>

#include <ipc/broad_phase/sweep_and_prune.hpp>

#ifdef IPC_TOOLKIT_WITH_SCALABLE_CCD
using namespace ipc; // not defined without Scalable CCD
#endif

void define_sweep_and_prune(py::module_& m)
{
#ifdef IPC_TOOLKIT_WITH_SCALABLE_CCD
    py::class_<SweepAndPrune, BroadPhase, std::shared_ptr<SweepAndPrune>>(
        m, "SweepAndPrune")
        .def(py::init());
#endif
}
