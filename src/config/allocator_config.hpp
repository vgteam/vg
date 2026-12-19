#ifndef VG_ALLOCATOR_CONFIG_HPP_INCLUDED
#define VG_ALLOCATOR_CONFIG_HPP_INCLUDED

/**
 * \file
 * Allocator configuration header. Used with either
 * allocator_config_jemalloc.cpp or allocator_config_system.cpp as appropriate
 * for the build.
 *
 * Contains startup functions and functions to manipulate memory profiling, if available.
 */
 
namespace vg {

/**
 * Interface for working with the memory allocator that is compiled into the build.
 */
struct AllocatorConfig {

    /**
     * If using a non-system memory allocator, initialize it to a safe
     * configuration in this runtime environment.
     */
    static void configure();

    /**
     * Turn memory profiling on or off, if available in the allocator.
     */
    static void set_profiling(bool should_profile);

    /**
     * Turn returning freed memory to the system in the background on or off,
     * if the allocator can. With it on, memory that is freed and not used
     * again stops counting against the process after a few seconds. Without
     * it, the allocator returns such memory only as a side effect of later
     * allocations and frees.
     *
     * This is not part of configure(), which runs for every vg command: a
     * subcommand that wants background purging calls this itself, so that the
     * setting applies to that command only. vg call does.
     */
    static void set_background_purging(bool should_purge);

    /**
     * Dump a memory profiling snapshot, if available in the allocator.
     */
    static void snapshot();

};

}
 
#endif
