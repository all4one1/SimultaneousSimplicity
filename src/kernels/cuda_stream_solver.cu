#include "cuda_stream_solver.h"

#include <cmath>
#include <stdexcept>
#include <string>

#include "../common/utilities_cuda.h"
#include "../CuPoisson/CuPoisson.h"
#include "stream.h"

__constant__ Configuration dev;

namespace
{
	void check_cuda(cudaError_t status, const char* operation)
	{
		if (status != cudaSuccess)
			throw std::runtime_error(std::string(operation) + " failed: " + cudaGetErrorString(status));
	}

	struct FieldPair
	{
		double* Arrays::*current;
		double* Arrays::*previous;
	};

	constexpr FieldPair stream_fields[] = {
		{ &Arrays::T, &Arrays::T0 },
		{ &Arrays::C, &Arrays::C0 },
		{ &Arrays::C2, &Arrays::C20 },
		{ &Arrays::ksi, &Arrays::ksi0 },
		{ &Arrays::omega, &Arrays::omega0 },
	};

	struct DeviceFields
	{
		Arrays values{};

		DeviceFields() = default;
		DeviceFields(const DeviceFields&) = delete;
		DeviceFields& operator=(const DeviceFields&) = delete;

		~DeviceFields()
		{
			for (const auto& [current, previous] : stream_fields)
			{
				cudaFree(values.*current);
				cudaFree(values.*previous);
			}
		}

		void allocate(std::size_t bytes)
		{
			for (const auto& [current, previous] : stream_fields)
			{
				allocate_buffer(values.*current, bytes);
				allocate_buffer(values.*previous, bytes);
			}
		}

	private:
		static void allocate_buffer(double*& buffer, std::size_t bytes)
		{
			check_cuda(cudaMalloc(&buffer, bytes), "cudaMalloc");
			check_cuda(cudaMemset(buffer, 0, bytes), "cudaMemset");
		}
	};

	class CudaStreamSolverImpl final : public CudaStreamSolver
	{
		std::size_t field_bytes;
		CudaLaunchSetup launch;
		DeviceFields fields;
		// CuPoisson retains this array and swaps the two stream-function arguments in place.
		void* poisson_args[3] = { &fields.values.ksi, &fields.values.ksi0, &fields.values.omega };
		CuPoisson poisson;

	public:
		explicit CudaStreamSolverImpl(const Grid& grid)
			: field_bytes(grid.bytes()), launch(grid.N, grid.nx, grid.ny, grid.nz)
		{
			GPU_ device;
			fields.allocate(field_bytes);
			poisson.set_kernel(grid.N, reinterpret_cast<void*>(stream_cuda::poisson_stream),
				poisson_args, { 0, 1 }, launch.grid2d, launch.block2d);
		}

		void upload_fields(const Arrays& host_fields, FieldSource source) override
		{
			for (const auto& [current, previous] : stream_fields)
			{
				// Initial conditions and full_reset leave device vorticity as it was.
				if (source == FieldSource::InitialConditions && current == &Arrays::omega)
					continue;

				check_cuda(cudaMemcpy(fields.values.*current, host_fields.*current, field_bytes,
					cudaMemcpyHostToDevice), "uploading the current CUDA field");
				check_cuda(cudaMemcpy(fields.values.*previous, host_fields.*current, field_bytes,
					cudaMemcpyHostToDevice), "uploading the previous CUDA field");
			}
		}

		void update_config(const Configuration& config) override
		{
			check_cuda(cudaMemcpyToSymbol(dev, &config, sizeof(config)), "copying CUDA configuration");
		}

		void step() override
		{
			auto& d = fields.values;
			stream_cuda::vorticity_full<<<launch.grid2d, launch.block2d>>>(d.omega, d.omega0, d.ksi, d.T, d.C);
			stream_cuda::temperature_2d_flux_full<<<launch.grid2d, launch.block2d>>>(d.T, d.T0, d.ksi);
			stream_cuda::concentration_2d_full<<<launch.grid2d, launch.block2d>>>(d.C, d.C0, d.ksi);
			swap_three<<<launch.grid1d, launch.block1d>>>(d.omega0, d.omega, d.T0, d.T, d.C0, d.C);
			check_cuda(cudaGetLastError(), "launching CUDA stream kernels");
			poisson.solve();
		}

		void download_fields(Arrays& host_fields) const override
		{
			for (const auto& field : stream_fields)
			{
				check_cuda(cudaMemcpy(host_fields.*field.current, fields.values.*field.current, field_bytes,
					cudaMemcpyDeviceToHost), "downloading a CUDA field");
			}
		}
	};
}

CudaStreamSolver* make_cuda_stream_solver(const Grid& grid)
{
	if (grid.N == 0)
		throw std::invalid_argument("Cannot initialize the CUDA stream solver for an empty grid");
	return new CudaStreamSolverImpl(grid);
}
