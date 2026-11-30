#pragma once

#include "../common/types.h"

class CudaStreamSolver
{
public:
	enum class FieldSource { InitialConditions, Recovery };

	virtual ~CudaStreamSolver() = default;
	virtual void upload_fields(const Arrays& fields, FieldSource source) = 0;
	virtual void update_config(const Configuration& config) = 0;
	virtual void step() = 0;
	virtual void download_fields(Arrays& fields) const = 0;
};

CudaStreamSolver* make_cuda_stream_solver(const Grid& grid);
