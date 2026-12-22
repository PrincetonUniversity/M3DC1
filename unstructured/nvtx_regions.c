/* ! Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES. All rights reserved. */

#ifdef M3DC1_ENABLE_NVTX
#include <nvtx3/nvToolsExt.h>
#endif

void m3dc1_nvtx_push(const char *name)
{
#ifdef M3DC1_ENABLE_NVTX
  nvtxRangePushA(name);
#else
  (void)name;
#endif
}

void m3dc1_nvtx_pop(void)
{
#ifdef M3DC1_ENABLE_NVTX
  nvtxRangePop();
#endif
}
