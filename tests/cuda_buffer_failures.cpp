#include <cassert>
#include <cstdlib>
#include <cstring>
#include <set>

enum cudaError_t { cudaSuccess, injectedFailure };
enum cudaMemcpyKind { cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost };

static std::set<void*> live;
static int failure_at;
static int calls;

static cudaError_t cudaMalloc(void** ptr, std::size_t bytes) {
    if (++calls == failure_at) return injectedFailure;
    *ptr = std::malloc(bytes);
    assert(*ptr);
    live.insert(*ptr);
    return cudaSuccess;
}

static cudaError_t cudaMemcpy(void* to, const void* from, std::size_t bytes, cudaMemcpyKind) {
    if (++calls == failure_at) return injectedFailure;
    std::memcpy(to, from, bytes);
    return cudaSuccess;
}

static void cudaFree(void* ptr) {
    assert(live.erase(ptr) == 1);
    std::free(ptr);
}

#include "../src/gpu/device_buffers.hpp"

int main() {
    const std::uint8_t inputs[] = {1, 2};
    const std::uint32_t offsets[] = {0};
    const std::uint32_t lengths[] = {2};
    for (failure_at = 1; failure_at <= 14; ++failure_at) {
        calls = 0;
        {
            kira_cuda::BatchBuffers<int> device;
            const auto status = device.prepare(inputs, 2, inputs, 2, offsets, offsets, lengths, lengths, 1);
            if (failure_at < 14) {
                assert(status == injectedFailure && calls == failure_at);
            } else {
                assert(status == cudaSuccess);
                int out = -1;
                assert(device.result.download(&out, 1) == injectedFailure);
                assert(out == -1);
            }
        }
        assert(live.empty());
    }
}
