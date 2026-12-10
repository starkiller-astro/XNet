/* Link-time injection for the native probe only. Forward all other calls to cuBLAS. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { EXECUTION_FAILED = 13 };

int __real_cublasDgetrfBatched(void *, int, void *, int, void *, void *, int);
int __real_cublasDgetrsBatched(void *, int, int, int, void *, int, void *, void *, int, void *, int);

static int inject(const char *operation)
{
    const char *failure = getenv("XNET_TEST_CUBLAS_FAILURE");
    printf("GPU_LIFECYCLE_VENDOR %s\n", operation);
    fflush(stdout);
    return failure && strcmp(failure, operation) == 0;
}

int __wrap_cublasDgetrfBatched(void *handle, int n, void *a, int lda, void *pivots, void *info, int batch)
{
    if (inject("cublasDgetrfBatched")) return EXECUTION_FAILED;
    return __real_cublasDgetrfBatched(handle, n, a, lda, pivots, info, batch);
}

int __wrap_cublasDgetrsBatched(void *handle, int trans, int n, int nrhs, void *a, int lda, void *pivots,
                             void *b, int ldb, void *info, int batch)
{
    if (inject("cublasDgetrsBatched")) return EXECUTION_FAILED;
    return __real_cublasDgetrsBatched(handle, trans, n, nrhs, a, lda, pivots, b, ldb, info, batch);
}
