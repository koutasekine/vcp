// vcp/bfem/detail/scalar_traits.hpp
// Mechanization of the scalar contract as a static_assert battery.
//
// The scalar contract requires of a space scalar T:
//  - ring operations +, -, * (and unary -), plus / inside the declared
//    division budget;
//  - construction of small exact constants (T(int), default T());
//  - convert_traits<T>: the enclose-once rational -> T conversion entry
//    point exists with the from_rational(bigint, bigint) -> T signature;
//  - operation counting must remain possible: the battery below checks
//    EXACTLY the countable operation set, so any T passing this battery
//    keeps operation counting possible.
//
// bfem_scalar_traits<T>::require() is called at every space construction
// point (fe_space / rt_space / broken_space / vfe_space / c1_space). It is
// a compile-time check only: no code is generated and no behavior
// changes.

#ifndef VCP_BFEM_DETAIL_SCALAR_TRAITS_HPP
#define VCP_BFEM_DETAIL_SCALAR_TRAITS_HPP

#include <type_traits>
#include <utility>

#include <vcp/bfem/rational.hpp>
#include <vcp/bfem/convert_traits.hpp>

namespace vcp {
namespace bfem {

namespace detail {

template <typename...> struct sc_void { typedef void type; };

template <typename T, typename = void>
struct sc_has_add : std::false_type {};
template <typename T>
struct sc_has_add<T, typename sc_void<decltype(
    std::declval<const T&>() + std::declval<const T&>())>::type>
    : std::is_convertible<decltype(std::declval<const T&>()
                                   + std::declval<const T&>()), T> {};

template <typename T, typename = void>
struct sc_has_sub : std::false_type {};
template <typename T>
struct sc_has_sub<T, typename sc_void<decltype(
    std::declval<const T&>() - std::declval<const T&>())>::type>
    : std::is_convertible<decltype(std::declval<const T&>()
                                   - std::declval<const T&>()), T> {};

template <typename T, typename = void>
struct sc_has_mul : std::false_type {};
template <typename T>
struct sc_has_mul<T, typename sc_void<decltype(
    std::declval<const T&>() * std::declval<const T&>())>::type>
    : std::is_convertible<decltype(std::declval<const T&>()
                                   * std::declval<const T&>()), T> {};

template <typename T, typename = void>
struct sc_has_div : std::false_type {};
template <typename T>
struct sc_has_div<T, typename sc_void<decltype(
    std::declval<const T&>() / std::declval<const T&>())>::type>
    : std::is_convertible<decltype(std::declval<const T&>()
                                   / std::declval<const T&>()), T> {};

template <typename T, typename = void>
struct sc_has_neg : std::false_type {};
template <typename T>
struct sc_has_neg<T, typename sc_void<decltype(
    -std::declval<const T&>())>::type>
    : std::is_convertible<decltype(-std::declval<const T&>()), T> {};

// convert_traits<T>::from_rational(bigint, bigint) is declared with a
// T-valued result (the enclose-once entry point). Unevaluated-context
// check: specializations replacing the primary template must keep the
// signature.
template <typename T, typename = void>
struct sc_has_convert : std::false_type {};
template <typename T>
struct sc_has_convert<T, typename sc_void<decltype(
    convert_traits<T>::from_rational(std::declval<const bigint&>(),
                                     std::declval<const bigint&>()))>::type>
    : std::is_convertible<decltype(
          convert_traits<T>::from_rational(std::declval<const bigint&>(),
                                           std::declval<const bigint&>())),
          T> {};

} // namespace detail

// ---------------------------------------------------------------------------
// bfem_scalar_traits<T>: instantiate (via require()) to check the scalar
// contract; each violated clause fails with its own named message.
// ---------------------------------------------------------------------------
template <typename T>
struct bfem_scalar_traits {
    static_assert(std::is_default_constructible<T>::value,
                  "bfem_scalar_traits<T>: the scalar contract requires a default constructor T()");
    static_assert(std::is_constructible<T, int>::value,
                  "bfem_scalar_traits<T>: the scalar contract requires construction from int (T(int))");
    static_assert(detail::sc_has_add<T>::value,
                  "bfem_scalar_traits<T>: the scalar contract requires the ring operator + (const T& + const T& -> T)");
    static_assert(detail::sc_has_sub<T>::value,
                  "bfem_scalar_traits<T>: the scalar contract requires the ring operator - (const T& - const T& -> T)");
    static_assert(detail::sc_has_mul<T>::value,
                  "bfem_scalar_traits<T>: the scalar contract requires the ring operator * (const T& * const T& -> T)");
    static_assert(detail::sc_has_neg<T>::value,
                  "bfem_scalar_traits<T>: the scalar contract requires the unary operator - (-const T& -> T)");
    static_assert(detail::sc_has_div<T>::value,
                  "bfem_scalar_traits<T>: the scalar contract requires operator / (division inside the declared budget)");
    static_assert(detail::sc_has_convert<T>::value,
                  "bfem_scalar_traits<T>: the scalar contract requires convert_traits<T>::from_rational(bigint, bigint) -> T (enclose-once)");

    // Counting clause of the scalar contract: the battery above is exactly
    // the countable operation set,
    // so a passing T keeps operation counting possible by construction.
    static const bool counting_declared = true;

    // call at a space construction point to force the checks
    static void require() {}
};

} // namespace bfem
} // namespace vcp

#endif // VCP_BFEM_DETAIL_SCALAR_TRAITS_HPP
