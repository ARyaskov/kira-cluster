#pragma once

#include <cstddef>
#include <cstdint>

namespace kira_cuda {

template <typename T>
class DeviceBuffer {
    T* ptr_ = nullptr;

public:
    DeviceBuffer() = default;
    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;

    ~DeviceBuffer() {
        if (ptr_) cudaFree(ptr_);
    }

    T* get() const { return ptr_; }

    cudaError_t allocate(std::size_t count) {
        void* allocated = nullptr;
        const auto status = cudaMalloc(&allocated, count * sizeof(T));
        if (status == cudaSuccess) ptr_ = static_cast<T*>(allocated);
        return status;
    }

    cudaError_t upload(const T* source, std::size_t count) {
        const auto status = allocate(count);
        if (status != cudaSuccess) return status;
        return cudaMemcpy(ptr_, source, count * sizeof(T), cudaMemcpyHostToDevice);
    }

    cudaError_t download(T* destination, std::size_t count) const {
        return cudaMemcpy(destination, ptr_, count * sizeof(T), cudaMemcpyDeviceToHost);
    }
};

template <typename Result>
struct BatchBuffers {
    DeviceBuffer<std::uint8_t> a, b;
    DeviceBuffer<std::uint32_t> a_off, b_off, a_len, b_len;
    DeviceBuffer<Result> result;

    cudaError_t prepare(
        const std::uint8_t* a_data, std::size_t a_size,
        const std::uint8_t* b_data, std::size_t b_size,
        const std::uint32_t* a_offsets, const std::uint32_t* b_offsets,
        const std::uint32_t* a_lengths, const std::uint32_t* b_lengths,
        std::size_t count
    ) {
        auto status = a.upload(a_data, a_size);
        if (status != cudaSuccess) return status;
        status = b.upload(b_data, b_size);
        if (status != cudaSuccess) return status;
        status = a_off.upload(a_offsets, count);
        if (status != cudaSuccess) return status;
        status = b_off.upload(b_offsets, count);
        if (status != cudaSuccess) return status;
        status = a_len.upload(a_lengths, count);
        if (status != cudaSuccess) return status;
        status = b_len.upload(b_lengths, count);
        if (status != cudaSuccess) return status;
        return result.allocate(count);
    }
};

}  // namespace kira_cuda
