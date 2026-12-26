#ifndef VG_WINDOWED_READ_SOURCE_INTERNAL_HPP_INCLUDED
#define VG_WINDOWED_READ_SOURCE_INTERNAL_HPP_INCLUDED

/** \file windowed_read_source_internal.hpp
 *
 * What the windowed read source shares with its backends and with no other module: the modes of
 * the fetch that a thread is making, and the key that tells reads apart.
 */

#include <string>

#include <vg/vg.pb.h>

namespace vg {

using namespace std;

/// The most windows a wide site's nodes can lie in for the site to be answered from those windows.
///
/// Those windows are fetched whole and cached. Neighbouring sites need the same windows, so their
/// reads are read once rather than once per site. A site over more windows is fetched by its own
/// node ranges, which reads less than its windows would.
constexpr size_t WIDE_QUERY_MAX_WINDOWS = 16;

/// Return what a fetch tells reads apart by: the name, and where the read starts.
///
/// Paired mates share a name. A fetch passes on the first read with each key, in file order.
string name_and_start(const Alignment& aln);

/// Whether this thread is in `for_each_read_below_floor`.
extern thread_local bool below_floor_fetch;
/// Whether this thread is in `for_each_secondary`.
extern thread_local bool secondary_fetch;
/// Whether this thread's fetch counts nothing: one of the reads below the floor, or of the
/// secondary records.
bool quiet_fetch();

}

#endif
