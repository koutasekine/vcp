// vcp/bfem/meshgen_rational.hpp
// Public alias for the exact rational scalar of the meshgen /
// conversion / exact-IO headers, plus
// a string parser convenience built on bigint::from_string.
//
// Lexical policy: no decimal literals, no floating
// point type tokens, integer literals only.

#ifndef VCP_BFEM_MESHGEN_RATIONAL_HPP
#define VCP_BFEM_MESHGEN_RATIONAL_HPP

#include <string>

#include <vcp/bfem/rational.hpp>

namespace vcp {
namespace bfem {

// The canonical exact rational type of the exact meshing pipeline.
// (rational.hpp already exposes the same alias; restated here so that this
// header is the documented public entry point.)
typedef detail::rational rational;

// Parses "num/den" or "num" (decimal, optional leading '+'/'-' on either
// part). Malformed input raises vcp::invalid_argument (from bigint parsing
// or the structural checks below). A zero denominator is not a format
// error; it surfaces as the vcp::domain_error thrown by rational itself.
inline rational rational_from_string(const std::string& s) {
    const std::string::size_type slash = s.find('/');
    if (slash == std::string::npos)
        return rational(detail::bigint::from_string(s), detail::bigint(1));
    if (s.find('/', slash + 1) != std::string::npos)
        vcp::throw_error<vcp::invalid_argument>(
            "vcp::bfem::rational_from_string: more than one '/'");
    if (slash == 0 || slash + 1 == s.size())
        vcp::throw_error<vcp::invalid_argument>(
            "vcp::bfem::rational_from_string: empty numerator or denominator");
    detail::bigint num = detail::bigint::from_string(s.substr(0, slash));
    detail::bigint den = detail::bigint::from_string(s.substr(slash + 1));
    return rational(num, den);
}

} // namespace bfem
} // namespace vcp

#endif // VCP_BFEM_MESHGEN_RATIONAL_HPP
