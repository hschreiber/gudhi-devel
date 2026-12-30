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
 * @file Slicer_persistence_backend.h
 * @brief Contains the @ref Gudhi::multi_persistence::Slicer_persistence_backend class.
 */

#ifndef GUDHI_MP_SLICER_PERSISTENCE_BACKEND_H_INCLUDED
#define GUDHI_MP_SLICER_PERSISTENCE_BACKEND_H_INCLUDED

#include <cstdint>
#include <memory>
#include <stdexcept>
#include <vector>

#include <gudhi/persistence_interval.h>
#include <gudhi/Multi_persistence/Slicer_complex_backend.h>

namespace Gudhi {
namespace multi_persistence {

/**
 * @ingroup multi_persistence
 *
 * @brief Interface of the classes computing the persistence of a slice for a @ref Slicer.
 *
 * A backend holds the state of one computation. It refers to the complex given to @ref initialize, which has to
 * outlive it. It can not be shared between computations running at the same time: use @ref clone for that.
 *
 * @tparam T Type of the elements of a slice.
 * @tparam I Index type of the cells.
 * @tparam D Dimension type.
 */
template <class T, class I = std::uint32_t, class D = int>
class Slicer_persistence_backend {
 public:
  using value_type = T;
  using Index = I;
  using Dimension = D;
  using Complex = Slicer_complex_topology<I, D>;
  using Bar = Gudhi::persistence_matrix::Persistence_interval<D, I>; /**< Births and deaths are cell indices. */
  using Barcode = std::vector<Bar>;
  using Map = std::vector<I>;
  using Cycle = std::vector<I>;

  virtual ~Slicer_persistence_backend() = default;

  /** @brief Returns a copy of the backend, including the state of its current computation. */
  [[nodiscard]] virtual std::unique_ptr<Slicer_persistence_backend> clone() const = 0;

  /** @brief True if the current computation was initialized on the given complex object. */
  [[nodiscard]] bool is_initialized_on(const Complex* cpx) const { return is_initialized() && complex_ == cpx; }

  /** @brief Implementations have to record the complex with @ref set_initialized_complex. */
  virtual void initialize(const Complex& cpx, const std::vector<T>& slice, bool ignoreInf = false) = 0;
  virtual void update(const std::vector<T>& slice, bool ignoreInf = false) = 0;
  [[nodiscard]] virtual bool is_initialized() const = 0;
  [[nodiscard]] virtual const Map& get_current_order() const = 0;
  [[nodiscard]] virtual Barcode get_barcode() = 0;

  /** @brief True if @ref update is cheaper than @ref initialize, but needs successive slices to be close. */
  [[nodiscard]] virtual bool is_vineyard() const { return false; }

  [[nodiscard]] virtual bool supports_representative_cycles() const { return false; }

  virtual std::vector<Cycle> get_all_representative_cycles([[maybe_unused]] bool update = true,
                                                           [[maybe_unused]] Dimension dim = -1) {
    throw std::logic_error("Representative cycles are not supported by this persistence backend.");
  }

  virtual Cycle get_representative_cycle([[maybe_unused]] Index barcodeIndex, [[maybe_unused]] bool update = true) {
    throw std::logic_error("Representative cycles are not supported by this persistence backend.");
  }

 protected:
  void set_initialized_complex(const Complex& cpx) { complex_ = &cpx; }

  Slicer_persistence_backend() = default;
  Slicer_persistence_backend(const Slicer_persistence_backend&) = default;
  Slicer_persistence_backend(Slicer_persistence_backend&&) noexcept = default;
  Slicer_persistence_backend& operator=(const Slicer_persistence_backend&) = default;
  Slicer_persistence_backend& operator=(Slicer_persistence_backend&&) noexcept = default;

 private:
  const Complex* complex_ = nullptr; /**< Complex of the current computation. */
};

}  // namespace multi_persistence
}  // namespace Gudhi

#endif  // GUDHI_MP_SLICER_PERSISTENCE_BACKEND_H_INCLUDED