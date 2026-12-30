#ifndef VG_ARTIFACTS_FIRST_EXCEPTION_HPP_INCLUDED
#define VG_ARTIFACTS_FIRST_EXCEPTION_HPP_INCLUDED

/** \file
 * Exceptions thrown on the threads of a parallel region, taken to the thread that started it.
 */

#include <atomic>
#include <exception>

namespace vg {

/// Keeps the first exception of the work it runs, on any number of threads: one that leaves an OpenMP
/// region or a thread's function ends the process, whatever catches there are around it.
class FirstException {
public:
    /// Run `work`, and nothing once any has thrown.
    template<typename Work>
    void run(const Work& work) noexcept {
        if (thrown.load()) {
            return;
        }
        try {
            work();
        } catch (...) {
            if (!thrown.exchange(true)) {
                error = std::current_exception();
            }
        }
    }

    /// Throw the exception kept, if any, once all the work has ended.
    void rethrow() const {
        if (error) {
            std::rethrow_exception(error);
        }
    }

private:
    std::atomic<bool> thrown{false};
    std::exception_ptr error;
};

}

#endif
