/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

/**
 * @file Slicer_complex_backend.h
 * @brief Contains the @ref Gudhi::multi_persistence::Slicer_complex_backend class.
 */

#ifndef GUDHI_MP_SLICER_COMPLEX_BACKEND_H_INCLUDED
#define GUDHI_MP_SLICER_COMPLEX_BACKEND_H_INCLUDED

#include <cstdint>
#include <ostream>
#include <vector>

namespace Gudhi {
namespace multi_persistence {

/**
 * @ingroup multi_persistence
 *
 * @brief Cells and boundaries of a complex: everything a @ref Slicer_persistence_backend needs to know about it.
 *
 * @tparam I Index type of the cells.
 * @tparam D Dimension type.
 */
template <class I = std::uint32_t, class D = int>
class Slicer_complex_topology {
 public:
  using Index = I;
  using Dimension = D;
  using Boundary_container = std::vector<std::vector<I>>;
  using Dimension_container = std::vector<D>;

  virtual ~Slicer_complex_topology() = default;

  [[nodiscard]] virtual Index get_number_of_cycle_generators() const = 0;
  [[nodiscard]] virtual Dimension get_max_dimension() const = 0;
  [[nodiscard]] virtual const Boundary_container& get_boundaries() const = 0;
  [[nodiscard]] virtual const Dimension_container& get_dimensions() const = 0;

 protected:
  Slicer_complex_topology() = default;
  Slicer_complex_topology(const Slicer_complex_topology&) = default;
  Slicer_complex_topology(Slicer_complex_topology&&) noexcept = default;
  Slicer_complex_topology& operator=(const Slicer_complex_topology&) = default;
  Slicer_complex_topology& operator=(Slicer_complex_topology&&) noexcept = default;
};

/**
 * @ingroup multi_persistence
 *
 * @brief What a @ref Slicer needs to know about a multi-parameter filtered complex.
 *
 * @tparam Filtration_value Type of the filtration values.
 * @tparam I Index type of the cells.
 * @tparam D Dimension type.
 */
template <class Filtration_value, class I = std::uint32_t, class D = int>
class Slicer_complex_backend : public Slicer_complex_topology<I, D> {
 public:
  [[nodiscard]] virtual I num_parameters() const = 0;
  [[nodiscard]] virtual const std::vector<Filtration_value>& get_filtration_values() const = 0;

  /** @brief Returns true if @p other is a complex of the same type with the same content. */
  [[nodiscard]] virtual bool is_equal(const Slicer_complex_backend& other) const = 0;
  virtual void print(std::ostream& stream) const = 0;

  friend std::ostream& operator<<(std::ostream& stream, const Slicer_complex_backend& complex) {
    complex.print(stream);
    return stream;
  }
};

}  // namespace multi_persistence
}  // namespace Gudhi

#endif  // GUDHI_MP_SLICER_COMPLEX_BACKEND_H_INCLUDED