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

// #include <memory>
#include <utility>
#include <algorithm>
#include <cstddef>
// #include <numeric>
// #include <ostream>
// #include <fstream>
// #include <iostream>
// #include <stdexcept>
// #include <string>
#include <type_traits>
#include <vector>
// #include <limits>
// #include <iomanip>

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

// /**
//  * @ingroup multi_persistence
//  *
//  * @brief Builds a slicer for the scc format file given. Assumes that every index appearing in a boundary in the file
//  * corresponds to a real line in the file (for example, the lowest dimension has always empty boundaries).
//  * See @ref Slicer::write_slicer_to_scc_file "write_slicer_to_scc_file" to write a slicer into a scc format file.
//  *
//  * @tparam Slicer The @ref Slicer class with any valid template combination.
//  * @param inFilePath Path to scc file.
//  * @param isRivetCompatible Set to true if the file is written such that Rivet can read it. See TODO ref.
//  * Default value: false.
//  * @param isReversed Set to true if the cells in the file are written in increasing dimension order instead of
//  * the standard decreasing order. Default value: false.
//  * @param shiftDimensions Indicates if there is a shift in the dimension written in the file: if the value is 0, it
//  * means that the smallest dimension is 0, if the value is positive, the smallest dimension is assumed to be
//  * `shiftDimensions` instead of 0, and if the value is negative, the `abs(shiftDimensions)` smallest dimensions in
//  * the file are ignored and the smallest remaining dimension is interpreted as 0. Default value: 0.
//  */
// template <class Slicer>
// inline Slicer build_slicer_from_scc_file(const std::string& inFilePath, bool isRivetCompatible = false,
//                                          bool isReversed = false, int shiftDimensions = 0) {
//   auto cpx = build_complex_from_scc_file<typename Slicer::Filtration_value, typename Slicer::Index,
//                                          typename Slicer::Dimension>(inFilePath, isRivetCompatible, isReversed,
//                                                                      shiftDimensions);
//   return Slicer(std::move(cpx));
// }

// /**
//  * @ingroup multi_persistence
//  *
//  * @brief Builds a slicer from the given bitmap. The bitmap here is a grid where each node contains a 1-critical
//  * filtration value, which will be interpreted as a vertex in a cubical complex. The filtration values of the higher
//  * dimensional cells are deduced by taking at each parameter the maximal value of its facets at this parameter.
//  *
//  * Note that for the bitmap to represent a valid multi-parameter filtration, all filtration values have to have the
//  * same number of parameters. The behaviour is undefined otherwise.
//  *
//  * @tparam Slicer The @ref Slicer class with any valid template combination.
//  * @param vertexValues Bitmap with 1-critical filtration values. Represented as a single vector, the next input
//  * parameter @p shape indicates the shape of the real bitmap.
//  * @param shape Shape of the bitmap. E.g., if @p shape is \f$ {3, 4} \f$, then the bitmap is a \f$ (4 x 3) \f$ grid
//  * with four lines and three columns. The vector @p vertexValues should then contain 12 elements: the three first
//  * elements will be read as the first line, the three next elements as the second line etc. until having 4 lines.
//  */
// template <class Slicer>
// inline Slicer build_slicer_from_bitmap(const std::vector<typename Slicer::Filtration_value>& vertexValues,
//                                        const std::vector<unsigned int>& shape) {
//   auto cpx =
//       build_complex_from_bitmap<typename Slicer::Filtration_value, typename Slicer::Index, typename Slicer::Dimension>(
//           vertexValues, shape);
//   return Slicer(std::move(cpx));
// }

// /**
//  * @ingroup multi_persistence
//  *
//  * @brief Builds a slicer from the given simplex tree. The inner complex will be ordered by dimension.
//  *
//  * @tparam Slicer The @ref Slicer class with any valid template combination.
//  * @tparam SimplexTreeOptions Class following the @ref SimplexTreeOptions concept such that
//  * @ref SimplexTreeOptions::Filtration_value follows the @ref MultiFiltrationValue concept.
//  * @param simplexTree Simplex tree to convert.
//  */
// template <class Slicer, class SimplexTreeOptions>
// inline Slicer build_slicer_from_simplex_tree(Simplex_tree<SimplexTreeOptions>& simplexTree) {
//   auto cpx = build_complex_from_simplex_tree<typename Slicer::Filtration_value, SimplexTreeOptions,
//                                              typename Slicer::Index, typename Slicer::Dimension>(simplexTree);
//   return Slicer(std::move(cpx));
// }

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