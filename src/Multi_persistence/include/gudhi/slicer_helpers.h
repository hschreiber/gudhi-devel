/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       David Loiseaux, Hannah Schreiber
 *
 *    Copyright (C) 2023 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

/**
 * @file slicer_helpers.h
 * @author David Loiseaux, Hannah Schreiber
 * @brief Contains the helper methods: @ref Gudhi::multi_persistence::build_complex_from_scc_file,
 * @ref Gudhi::multi_persistence::write_complex_to_scc_file,
 * @ref Gudhi::multi_persistence::build_complex_from_bitmap,
 * @ref Gudhi::multi_persistence::build_complex_from_simplex_tree,
 * @ref Gudhi::multi_persistence::build_slicer_from_scc_file,
 * @ref Gudhi::multi_persistence::build_slicer_from_bitmap,
 * @ref Gudhi::multi_persistence::build_slicer_from_simplex_tree.
 * @ref Gudhi::multi_persistence::persistence_on_slices.
 */

#ifndef GUDHI_MP_SLICER_HELPERS_H_
#define GUDHI_MP_SLICER_HELPERS_H_

#include <utility>
#include <algorithm>
#include <cstddef>
#include <type_traits>
#include <vector>

#ifdef GUDHI_USE_TBB
#include <oneapi/tbb/enumerable_thread_specific.h>
#include <oneapi/tbb/parallel_for.h>
#endif

#include <boost/range/iterator_range_core.hpp>

#include <gudhi/Debug_utils.h>
#include <gudhi/simple_mdspan.h>
#include <gudhi/Multi_parameter_filtered_complex.h>
#include <gudhi/Bitmap_cubical_complex.h>
#include <gudhi/Simplex_tree.h>
#include <gudhi/Multi_filtration/multi_filtration_utils.h>
#include <gudhi/Multi_filtration/multi_filtration_conversions.h>
#include <gudhi/Multi_persistence/Line.h>
#include <gudhi/Multi_persistence/complex_helpers.h>

namespace Gudhi {
namespace multi_persistence {

namespace detail {

/**
 * @ingroup multi_persistence
 * @private
 */
template <bool idx, class U, class Slicer, class F>
inline std::vector<typename Slicer::template Multi_dimensional_flat_barcode<U>> _persistence_on_slices(
    Slicer& slicer, F&& ini_slicer, unsigned int size, [[maybe_unused]] bool ignoreInf = false) {
  using Barcode = typename Slicer::template Multi_dimensional_flat_barcode<U>;

  if (size == 0) return {};

  std::vector<Barcode> out(size);

  if (slicer.get_persistence_algorithm()->is_vineyard()) {
    std::forward<F>(ini_slicer)(slicer, 0);
    slicer.initialize_persistence_computation(false);
    out[0] = slicer.template get_flat_barcode<true, U, idx>();
    for (auto i = 1U; i < size; ++i) {
      std::forward<F>(ini_slicer)(slicer, i);
      slicer.update_persistence_computation();
      out[i] = slicer.template get_flat_barcode<true, U, idx>();
    }
  } else {
#ifdef GUDHI_USE_TBB
    // each thread needs its own persistence computation
    using Backend = typename Slicer::Persistence;
    tbb::enumerable_thread_specific<std::pair<Slicer, std::unique_ptr<Backend>>> threadLocals([&]() {
      auto backend = slicer.get_persistence_algorithm()->clone();
      Slicer copy(slicer);
      copy.set_persistence_algorithm(backend.get());
      return std::make_pair(std::move(copy), std::move(backend));
    });
    tbb::parallel_for(static_cast<unsigned int>(0), size, [&](const unsigned int& i) {
      Slicer& s = threadLocals.local().first;
      tbb::this_task_arena::isolate([&] {
        std::forward<F>(ini_slicer)(s, i);  // includes another tbb::parallel_for, so needs to be isolated because of s
        s.initialize_persistence_computation(ignoreInf);
        out[i] = s.template get_flat_barcode<true, U, idx>();
      });
    });
#else
    for (auto i = 0U; i < size; ++i) {
      std::forward<F>(ini_slicer)(slicer, i);
      slicer.initialize_persistence_computation(ignoreInf);
      out[i] = slicer.template get_flat_barcode<true, U, idx>();
    }
#endif
  }

  return out;
}

}  // namespace detail

/**
 * @ingroup multi_persistence
 *
 * @brief Returns the barcodes of all the given lines. A line is represented as a pair with the first element being
 * a point on the line and the second element a vector giving the positive direction of the line. The direction
 * container can be empty: then the slope is assumed to be 1.
 *
 * @tparam U Type of filtration values in the output barcode.
 * @tparam idx If true, the complex indices instead of the actual filtration values are used for the bars. It is
 * recommended to use an integer type for `U` in that case. Default value: false.
 * @tparam Slicer @ref Slicer class with any valid template combination.
 * @tparam PointRange Range with size() and operator[] method. The operator[] method must return a
 * type with the same methods and an arithmetic value type. Default: std::vector<std::vector<int>>.
 * @tparam DirectionRange Range with size() and operator[] method. The operator[] method must return a
 * type with the same methods and an arithmetic value type. Default: std::vector<std::vector<int>>.
 * @param slicer Slicer from which to compute persistence.
 * @param basePoints Vector of base points for the lines. The dimension of a point has to correspond to the number
 * of parameters in the slicer.
 * @param directions Vector of directions for the lines. A direction has to have the same dimension than a point.
 * Can be empty, then the slope is assumed to be 1.
 * @param ignoreInf If true, all cells at infinity filtration values are ignored when computing, resulting
 * potentially in less storage use and better performance. But the parameter will be ignored if
 * PersistenceAlgorithm::is_vine is true. Default value: false.
 */
template <class U, bool idx = false, class Slicer, class PointRange = std::vector<std::vector<int>>,
          class DirectionRange = std::vector<std::vector<int>>>
inline std::vector<typename Slicer::template Multi_dimensional_flat_barcode<U>> persistence_on_slices(
    Slicer& slicer, const PointRange& basePoints, const DirectionRange& directions, bool ignoreInf = false) {
  if (basePoints.size() == 0) return {};

  GUDHI_CHECK(directions.size() == 0 || directions.size() == basePoints.size(),
              "There should be as many directions than base points.");
  GUDHI_CHECK(basePoints[0].size() == slicer.get_number_of_parameters(),
              "There should be as many directions than base points.");

  using T = std::decay_t<decltype(basePoints[0][0])>;

  return detail::_persistence_on_slices<idx, U>(
      slicer,
      [&](auto& s, std::size_t i) {
        if (directions.size() == 0)
          s.push_to(Line<T>(basePoints[i]));
        else
          s.push_to(Line<T>(basePoints[i], directions[i]));
      },
      basePoints.size(), ignoreInf);
}

/**
 * @ingroup multi_persistence
 *
 * @brief Returns the barcodes of all the given slices.
 *
 * @tparam U Type of filtration values in the output barcode.
 * @tparam idx If true, the complex indices instead of the actual filtration values are used for the bars. It is
 * recommended to use an integer type for `U` in that case. Default value: false.
 * @tparam Slicer @ref Slicer class with any valid template combination.
 * @tparam SliceRange Range with size() and operator[] method. The operator[] method must return a
 * type with the same methods and a value type convertible to @ref Slicer::value_type.
 * Default: std::vector<std::vector<int>>.
 * @param slicer Slicer from which to compute persistence.
 * @param slices Vector of slices. A slice has to has as many elements than cells in the slicer.
 * @param ignoreInf If true, all cells at infinity filtration values are ignored when computing, resulting
 * potentially in less storage use and better performance. But the parameter will be ignored if
 * PersistenceAlgorithm::is_vine is true. Default value: false.
 */
template <class U, bool idx = false, class Slicer, class SliceRange = std::vector<std::vector<int>>>
inline std::vector<typename Slicer::template Multi_dimensional_flat_barcode<U>> persistence_on_slices(
    Slicer& slicer, const SliceRange& slices, bool ignoreInf = false) {
  GUDHI_CHECK(slices.size() == 0 || slices[0].size() == slicer.get_number_of_cycle_generators(),
              "There should be as many elements in a slice than cells in the slicer.");

  return detail::_persistence_on_slices<idx, U>(
      slicer, [&](auto& s, std::size_t i) { s.set_slice(slices[i]); }, slices.size(), ignoreInf);
}

}  // namespace multi_persistence
}  // namespace Gudhi

#endif  // GUDHI_MP_SLICER_HELPERS_H_