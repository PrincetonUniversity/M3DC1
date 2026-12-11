/* ! Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES. All rights reserved. */

/* NVPL is optional. When its OpenMP library is preloaded, these weak symbols
 * resolve to NVPL's threading control and the OpenMP runtime. */
extern void nvpl_blas_set_num_threads(int) __attribute__((weak));
extern int omp_in_parallel(void) __attribute__((weak));

void m3dc1_nvpl_blas_set_num_threads(int nthreads) {
  /* An enclosing OpenMP region has already limited NVPL to one thread.
   * Changing the global limit from a worker could affect sibling workers. */
  if (omp_in_parallel && omp_in_parallel())
    return;
  if (nvpl_blas_set_num_threads)
    nvpl_blas_set_num_threads(nthreads);
}
