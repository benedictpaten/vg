#ifndef VG_STAGE_TIMER_HPP_INCLUDED
#define VG_STAGE_TIMER_HPP_INCLUDED

/** \file
 * Timers of the stages of a call, whose lines go to standard error with the progress messages.
 */

#include <chrono>
#include <ctime>
#include <iostream>
#include <sstream>
#include <string>

#include <sys/resource.h>

namespace vg::multipass {

/**
 * Times a stage of a call, from when it is made to `stop()` or its end, and then writes a line with
 * the seconds it took by the clock, those of its own thread's CPU, and those of the CPU of the whole
 * process and the programs that ended in it. The three together say whether a stage ran on one
 * thread, on many, or waited. A stage that took less than `least` seconds has no line.
 */
class StageTimer {
public:
    /// Whether the timers write their lines, as they do where progress is shown.
    static inline bool enabled = false;

    explicit StageTimer(std::string name, double least = 1.0)
        : name(std::move(name)), least(least), start(Clock::now()),
          own(thread_cpu()), all(process_cpu()) {}

    StageTimer(const StageTimer&) = delete;
    StageTimer& operator=(const StageTimer&) = delete;

    ~StageTimer() { stop(); }

    /// End the stage, and write its line.
    void stop() {
        if (stopped) {
            return;
        }
        stopped = true;
        const double took = std::chrono::duration<double>(Clock::now() - start).count();
        if (!enabled || took < least) {
            return;
        }
        std::ostringstream line;
        line << std::fixed;
        line.precision(1);
        line << "[vg call] time: " << name << ": " << took << " s, thread CPU "
             << thread_cpu() - own << " s, process CPU " << process_cpu() - all << " s\n";
        // In one piece, as other threads write too.
        std::cerr << line.str() << std::flush;
    }

    /// End the stage, and start another named `next`.
    void next(std::string next) {
        stop();
        name = std::move(next);
        start = Clock::now();
        own = thread_cpu();
        all = process_cpu();
        stopped = false;
    }

private:
    using Clock = std::chrono::steady_clock;

    static double thread_cpu() {
        timespec now{};
        clock_gettime(CLOCK_THREAD_CPUTIME_ID, &now);
        return (double)now.tv_sec + 1e-9 * (double)now.tv_nsec;
    }

    static double process_cpu() {
        double seconds = 0.0;
        for (const int who : {RUSAGE_SELF, RUSAGE_CHILDREN}) {
            rusage used{};
            getrusage(who, &used);
            seconds += (double)(used.ru_utime.tv_sec + used.ru_stime.tv_sec)
                       + 1e-6 * (double)(used.ru_utime.tv_usec + used.ru_stime.tv_usec);
        }
        return seconds;
    }

    std::string name;
    double least;
    Clock::time_point start;
    double own;
    double all;
    bool stopped = false;
};

}

#endif
