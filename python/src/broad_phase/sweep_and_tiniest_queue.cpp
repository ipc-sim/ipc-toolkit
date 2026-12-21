#include <common.hpp>

#include <ipc/broad_phase/sweep_and_tiniest_queue.hpp>

#if defined(IPC_TOOLKIT_WITH_CUDA) && defined(IPC_TOOLKIT_WITH_SCALABLE_CCD)
using namespace ipc; // not defined without CUDA and Scalable CCD
#endif

void define_sweep_and_tiniest_queue(py::module_& m)
{
#if defined(IPC_TOOLKIT_WITH_CUDA) && defined(IPC_TOOLKIT_WITH_SCALABLE_CCD)
    py::class_<
        SweepAndTiniestQueue, BroadPhase,
        std::shared_ptr<SweepAndTiniestQueue>>(m, "SweepAndTiniestQueue")
        .def(py::init());
#endif
}
