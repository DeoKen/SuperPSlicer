// The version number of this fork, set in version.inc.
#ifndef slic3r_ForkVersion_hpp_
#define slic3r_ForkVersion_hpp_

namespace Slic3r {

// The version shown to the user, such as "2.9.8.01": the version of PrusaSlicer the fork is based on (SLIC3R_VERSION) and the release of
// the fork. SLIC3R_VERSION is the one to compare with the versions of projects, profiles and updates: Semver only reads three numbers.
// Not in libslic3r_version.h, which is included everywhere: a new number would compile the whole program again.
extern const char * const FORK_VERSION;
// Such as "SuperPSlicer-2.9.8.01+fork".
extern const char * const FORK_BUILD_ID;

} // namespace Slic3r

#endif /* slic3r_ForkVersion_hpp_ */
