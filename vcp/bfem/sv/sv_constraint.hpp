// vcp/bfem/sv/sv_constraint.hpp
// Scott-Vogelius parts: the integer sparse constraint row
// shared by sv_rows (generation) and
// linear_reduction (consumption).
//
// The struct is parameter-free: dofs and coefficients are plain integers.

#ifndef VCP_BFEM_SV_SV_CONSTRAINT_HPP
#define VCP_BFEM_SV_SV_CONSTRAINT_HPP

#include <vector>

namespace vcp {
namespace bfem {

// one integer constraint row: sum_k coef[k] * x_{dof[k]} = 0
struct sv_constraint {
    std::vector<int> dof;
    std::vector<int> coef;
};

} // namespace bfem
} // namespace vcp

#endif // VCP_BFEM_SV_SV_CONSTRAINT_HPP
