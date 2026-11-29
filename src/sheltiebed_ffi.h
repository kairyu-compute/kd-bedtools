#ifndef SHELTIEBED_FFI_H
#define SHELTIEBED_FFI_H

#ifdef __cplusplus
extern "C" {
#endif

#define SHELTIEBED_FALLBACK_UPSTREAM (-2)
#define SHELTIEBED_VERSION "0.1.0rc1"

/* Attempt to execute a verified BED fast path in Rust (libsheltiebed_core.a).
 * Returns 0 on success, >0 on runtime error, or SHELTIEBED_FALLBACK_UPSTREAM (-2)
 * when the subcommand, flags, or input format should run through upstream bedtools2 C++.
 */
int sheltiebed_try_fastpath(int argc, const char *const *argv);

#ifdef __cplusplus
}
#endif

#endif /* SHELTIEBED_FFI_H */
