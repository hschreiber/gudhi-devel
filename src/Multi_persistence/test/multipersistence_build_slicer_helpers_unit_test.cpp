/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2025 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#include <algorithm>
#include <cstdint>
#include <initializer_list>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <vector>

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE "multi_persistence"
#include <boost/test/unit_test.hpp>
#include <boost/mpl/list.hpp>

#include <gudhi/Simplex_tree.h>
#include <gudhi/Multi_parameter_filtered_complex.h>
#include <gudhi/Projective_cover_kernel.h>
#include <gudhi/Multi_filtration/Flat_array_filtration.h>
#include <gudhi/Multi_filtration/Nested_array_filtration.h>
#include <gudhi/Multi_parameter_filtration_value.h>
#include <gudhi/slicer_helpers.h>
#include <gudhi/Slicer.h>
#include <gudhi/Multi_persistence/Persistence_interface_cohomology.h>
#include <gudhi/multi_simplex_tree_helpers.h>
#include <gudhi/Multi_persistence/complex_helpers.h>

using Gudhi::multi_filtration::Flat_array_filtration;
using Gudhi::multi_filtration::Multi_parameter_filtration_value;
using Gudhi::multi_filtration::Nested_array_filtration;
using Gudhi::multi_persistence::build_complex_from_bitmap;
using Gudhi::multi_persistence::build_complex_from_scc_file;
using Gudhi::multi_persistence::build_complex_from_simplex_tree;
using Gudhi::multi_persistence::Multi_parameter_filtered_complex;
using Gudhi::multi_persistence::Persistence_interface_cohomology;
using Gudhi::multi_persistence::Projective_cover_kernel;
using Gudhi::multi_persistence::Simplex_tree_options_multidimensional_filtration;
using Gudhi::multi_persistence::Slicer;
using Gudhi::multi_persistence::write_complex_to_scc_file;

using list_of_tested_variants = boost::mpl::list<Multi_parameter_filtration_value<Flat_array_filtration<double>>,
                                                 Multi_parameter_filtration_value<Nested_array_filtration<double>>>;

using I = std::uint32_t;
using D = int;

template <class Fil>
Multi_parameter_filtered_complex<Fil, I, D> build_input_complex() {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using FC = typename Complex::Filtration_value_container;
  using BC = typename Complex::Boundary_container;
  using DC = typename Complex::Dimension_container;
  using ini = std::initializer_list<typename Fil::value_type>;

  BC bc = {{}, {}, {}, {}, {}, {0, 4}, {1, 4}, {0, 1}, {2, 4}, {3, 4}, {2, 3}, {1, 3}, {5, 6, 7}, {8, 9, 10}};

  DC dc = {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 2, 2};

  FC fc = {ini{0.636869, 0.0729406},
           ini{1.27032, 0.0729406},
           ini{0.686347, 0.188994},
           ini{1.27611, 0.188994},
           ini{0.144742, 0.2130470},
           ini{0.287974, 0.2130470},
           ini{0.151118, 0.2130471},
           ini{0.29683, 0.2130471},
           ini{0.232049, 0.226328},
           ini{0.416981, 0.226328},
           ini{0.454557, 0.226328},
           ini{0.635158, 0.226328},
           ini{0.639283, 0.226328},
           ini{0.82801, 0.226328}};

  return Complex(bc, dc, fc);
}

// A slicer referring to a built complex has to be directly usable.
template <class Complex>
void test_complex_is_usable_by_slicer(const Complex& cpx) {
  using Fil = typename Complex::Filtration_value;
  Persistence_interface_cohomology<Fil> pers;
  Slicer slicer(&cpx, &pers);
  BOOST_CHECK(slicer.get_filtered_complex() == &cpx);
  BOOST_CHECK_EQUAL(slicer.get_number_of_cycle_generators(), cpx.get_number_of_cycle_generators());
  BOOST_CHECK_EQUAL(slicer.get_number_of_parameters(), cpx.num_parameters());

  std::vector<typename Fil::value_type> slice(cpx.get_number_of_cycle_generators());
  std::iota(slice.begin(), slice.end(), 0);
  slicer.set_slice(slice);
  slicer.initialize_persistence_computation();
  BOOST_CHECK_EQUAL(slicer.get_barcode().size(), static_cast<std::size_t>(cpx.get_max_dimension() + 1));
}

BOOST_AUTO_TEST_CASE_TEMPLATE(complex_scc_file_io, Fil, list_of_tested_variants) {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using FC = typename Complex::Filtration_value_container;
  using BC = typename Complex::Boundary_container;
  using DC = typename Complex::Dimension_container;
  using ini = std::initializer_list<typename Fil::value_type>;
  const std::string filePath = "scc_test.txt";
  int degree = 1;
  bool rivetCompatible = false;
  bool ignoreLastGenerators = false;
  bool reverse = false;
  int dimShift = 0;

  Complex in_cpx = build_input_complex<Fil>();
  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  auto out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);
  static_assert(std::is_same_v<decltype(out_cpx), Complex>);
  test_complex_is_usable_by_slicer(out_cpx);

  // columns within a same dimension are reversed in order when reverse == false
  BC bc = {{}, {}, {}, {}, {}, {1, 3}, {1, 2}, {0, 1}, {0, 2}, {3, 4}, {0, 3}, {0, 4}, {6, 7, 8}, {9, 10, 11}};
  DC dc = {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 2, 2};
  FC fc = {ini{0.144742, 0.2130470},
           ini{1.27611, 0.188994},
           ini{0.686347, 0.188994},
           ini{1.27032, 0.0729406},
           ini{0.636869, 0.0729406},
           ini{0.635158, 0.226328},
           ini{0.454557, 0.226328},
           ini{0.416981, 0.226328},
           ini{0.232049, 0.226328},
           ini{0.29683, 0.2130471},
           ini{0.151118, 0.2130471},
           ini{0.287974, 0.2130470},
           ini{0.82801, 0.226328},
           ini{0.639283, 0.226328}};

  BOOST_CHECK(bc == out_cpx.get_boundaries());
  BOOST_CHECK(dc == out_cpx.get_dimensions());
  BOOST_CHECK(fc == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(in_cpx.get_max_dimension(), out_cpx.get_max_dimension());

  rivetCompatible = true;

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(bc == out_cpx.get_boundaries());
  BOOST_CHECK(dc == out_cpx.get_dimensions());
  BOOST_CHECK(fc == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(in_cpx.get_max_dimension(), out_cpx.get_max_dimension());

  rivetCompatible = false;
  reverse = true;

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(in_cpx.get_boundaries() == out_cpx.get_boundaries());
  BOOST_CHECK(in_cpx.get_dimensions() == out_cpx.get_dimensions());
  BOOST_CHECK(in_cpx.get_filtration_values() == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(in_cpx.get_max_dimension(), out_cpx.get_max_dimension());

  ignoreLastGenerators = true;
  reverse = false;

  bc = {{}, {}, {}, {}, {}, {}, {}, {1, 2, 3}, {4, 5, 6}};
  dc = {1, 1, 1, 1, 1, 1, 1, 2, 2};
  fc = {ini{0.635158, 0.226328},
        ini{0.454557, 0.226328},
        ini{0.416981, 0.226328},
        ini{0.232049, 0.226328},
        ini{0.29683, 0.2130471},
        ini{0.151118, 0.2130471},
        ini{0.287974, 0.2130470},
        ini{0.82801, 0.226328},
        ini{0.639283, 0.226328}};

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(bc == out_cpx.get_boundaries());
  BOOST_CHECK(dc == out_cpx.get_dimensions());
  BOOST_CHECK(fc == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(2, out_cpx.get_max_dimension());

  reverse = true;

  bc = {{}, {}, {}, {}, {}, {0, 4}, {1, 4}, {0, 1}, {2, 4}, {3, 4}, {2, 3}, {1, 3}};
  dc = {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1};
  fc = {ini{0.636869, 0.0729406},
        ini{1.27032, 0.0729406},
        ini{0.686347, 0.188994},
        ini{1.27611, 0.188994},
        ini{0.144742, 0.2130470},
        ini{0.287974, 0.2130470},
        ini{0.151118, 0.2130471},
        ini{0.29683, 0.2130471},
        ini{0.232049, 0.226328},
        ini{0.416981, 0.226328},
        ini{0.454557, 0.226328},
        ini{0.635158, 0.226328}};

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(bc == out_cpx.get_boundaries());
  BOOST_CHECK(dc == out_cpx.get_dimensions());
  BOOST_CHECK(fc == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(1, out_cpx.get_max_dimension());

  ignoreLastGenerators = false;
  reverse = false;
  degree = 0;
  dimShift = -1;

  bc = {{}, {}, {}, {}, {}, {1, 3}, {1, 2}, {0, 1}, {0, 2}, {3, 4}, {0, 3}, {0, 4}, {6, 7, 8}, {9, 10, 11}};
  dc = {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 2, 2};
  fc = {ini{0.144742, 0.2130470},
        ini{1.27611, 0.188994},
        ini{0.686347, 0.188994},
        ini{1.27032, 0.0729406},
        ini{0.636869, 0.0729406},
        ini{0.635158, 0.226328},
        ini{0.454557, 0.226328},
        ini{0.416981, 0.226328},
        ini{0.232049, 0.226328},
        ini{0.29683, 0.2130471},
        ini{0.151118, 0.2130471},
        ini{0.287974, 0.2130470},
        ini{0.82801, 0.226328},
        ini{0.639283, 0.226328}};

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(bc == out_cpx.get_boundaries());
  BOOST_CHECK(dc == out_cpx.get_dimensions());
  BOOST_CHECK(fc == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(in_cpx.get_max_dimension(), out_cpx.get_max_dimension());

  reverse = true;

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(in_cpx.get_boundaries() == out_cpx.get_boundaries());
  BOOST_CHECK(in_cpx.get_dimensions() == out_cpx.get_dimensions());
  BOOST_CHECK(in_cpx.get_filtration_values() == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(in_cpx.get_max_dimension(), out_cpx.get_max_dimension());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(complex_scc_file_io2, Fil, list_of_tested_variants) {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using FC = typename Complex::Filtration_value_container;
  using BC = typename Complex::Boundary_container;
  using DC = typename Complex::Dimension_container;
  using ini = std::initializer_list<typename Fil::value_type>;
  const std::string filePath = "scc_test.txt";
  int degree = 1;
  bool rivetCompatible = false;
  bool ignoreLastGenerators = false;
  bool reverse = false;
  int dimShift = 0;

  Complex in_cpx({{}, {}, {}}, {0, 0, 0}, {ini{0, 0}, ini{1, 1}, ini{2, 2}});
  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  auto out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);
  static_assert(std::is_same_v<decltype(out_cpx), Complex>);
  test_complex_is_usable_by_slicer(out_cpx);

  // columns within a same dimension are reversed in order when reverse == false
  BC bc = {{}, {}, {}};
  DC dc = {0, 0, 0};
  FC fc = {ini{2, 2}, ini{1, 1}, ini{0, 0}};

  BOOST_CHECK(bc == out_cpx.get_boundaries());
  BOOST_CHECK(dc == out_cpx.get_dimensions());
  BOOST_CHECK(fc == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(in_cpx.get_max_dimension(), out_cpx.get_max_dimension());

  rivetCompatible = true;

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(bc == out_cpx.get_boundaries());
  BOOST_CHECK(dc == out_cpx.get_dimensions());
  BOOST_CHECK(fc == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(in_cpx.get_max_dimension(), out_cpx.get_max_dimension());

  rivetCompatible = false;
  reverse = true;

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(in_cpx.get_boundaries() == out_cpx.get_boundaries());
  BOOST_CHECK(in_cpx.get_dimensions() == out_cpx.get_dimensions());
  BOOST_CHECK(in_cpx.get_filtration_values() == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(in_cpx.get_max_dimension(), out_cpx.get_max_dimension());

  ignoreLastGenerators = true;
  reverse = false;

  bc = {};
  dc = {};
  fc = {};

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(bc == out_cpx.get_boundaries());
  BOOST_CHECK(dc == out_cpx.get_dimensions());
  BOOST_CHECK(fc == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(-1, out_cpx.get_max_dimension());

  reverse = true;

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(bc == out_cpx.get_boundaries());
  BOOST_CHECK(dc == out_cpx.get_dimensions());
  BOOST_CHECK(fc == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(-1, out_cpx.get_max_dimension());

  ignoreLastGenerators = false;
  reverse = false;
  degree = 0;
  dimShift = -1;

  bc = {{}, {}, {}};
  dc = {0, 0, 0};
  fc = {ini{2, 2}, ini{1, 1}, ini{0, 0}};

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(bc == out_cpx.get_boundaries());
  BOOST_CHECK(dc == out_cpx.get_dimensions());
  BOOST_CHECK(fc == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(in_cpx.get_max_dimension(), out_cpx.get_max_dimension());

  reverse = true;

  write_complex_to_scc_file(filePath, in_cpx, degree, rivetCompatible, ignoreLastGenerators, false, reverse);
  out_cpx = build_complex_from_scc_file<Complex>(filePath, rivetCompatible, reverse, dimShift);

  BOOST_CHECK(in_cpx.get_boundaries() == out_cpx.get_boundaries());
  BOOST_CHECK(in_cpx.get_dimensions() == out_cpx.get_dimensions());
  BOOST_CHECK(in_cpx.get_filtration_values() == out_cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(in_cpx.get_max_dimension(), out_cpx.get_max_dimension());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(complex_scc_file_needs_ordered_complex, Fil, list_of_tested_variants) {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using ini = std::initializer_list<typename Fil::value_type>;

  const std::string filePath = "scc_test_unordered.txt";

  // an edge placed before its vertices
  Complex cpx({{1, 2}, {}, {}}, {1, 0, 0}, {ini{1, 1}, ini{0, 1}, ini{1, 0}});
  BOOST_CHECK_THROW(write_complex_to_scc_file(filePath, cpx), std::invalid_argument);

  auto sorted = build_permuted_complex(cpx).first;
  write_complex_to_scc_file(filePath, sorted, 1, false, false, false, true);
  auto out = build_complex_from_scc_file<Complex>(filePath, false, true);
  BOOST_CHECK(out == sorted);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(complex_bitmap_io, Fil, list_of_tested_variants) {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using FC = typename Complex::Filtration_value_container;
  using BC = typename Complex::Boundary_container;
  using DC = typename Complex::Dimension_container;
  using ini = std::initializer_list<typename Fil::value_type>;

  std::vector<Fil> vertexValues = {ini{0.636869, 0.0729406},
                                   ini{1.27032, 0.0729406},
                                   ini{0.686347, 0.188994},
                                   ini{1.27611, 0.188994},
                                   ini{0.144742, 0.2130470},
                                   ini{0.287974, 0.2130470},
                                   ini{0.151118, 0.2130471},
                                   ini{0.29683, 0.2130471},
                                   ini{0.232049, 0.226328}};
  std::vector<unsigned int> shape = {3, 3};

  auto cpx = build_complex_from_bitmap<Complex>(vertexValues, shape);
  static_assert(std::is_same_v<decltype(cpx), Complex>);

  BC bc = {{},
           {},
           {},
           {},
           {},
           {},
           {},
           {},
           {},
           {0, 1},
           {1, 2},
           {0, 3},
           {1, 4},
           {2, 5},
           {3, 4},
           {4, 5},
           {3, 6},
           {4, 7},
           {5, 8},
           {6, 7},
           {7, 8},
           {9, 11, 12, 14},
           {10, 12, 13, 15},
           {14, 16, 17, 19},
           {15, 17, 18, 20}};
  DC dc = {0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2};
  FC fc = {ini{0.636869, 0.0729406},  // 0
           ini{1.27032, 0.0729406},   // 1
           ini{0.686347, 0.188994},   // 2
           ini{1.27611, 0.188994},    // 3
           ini{0.144742, 0.2130470},  // 4
           ini{0.287974, 0.2130470},  // 5
           ini{0.151118, 0.2130471},  // 6
           ini{0.29683, 0.2130471},   // 7
           ini{0.232049, 0.226328},   // 8
           ini{1.27032, 0.0729406},   // 0 1
           ini{1.27032, 0.188994},    // 1 2
           ini{1.27611, 0.188994},    // 0 3
           ini{1.27032, 0.2130470},   // 1 4
           ini{0.686347, 0.2130470},  // 2 5
           ini{1.27611, 0.2130470},   // 3 4
           ini{0.287974, 0.2130470},  // 4 5
           ini{1.27611, 0.2130471},   // 3 6
           ini{0.29683, 0.2130471},   // 4 7
           ini{0.287974, 0.226328},   // 5 8
           ini{0.29683, 0.2130471},   // 6 7
           ini{0.29683, 0.226328},    // 7 8
           ini{1.27611, 0.2130470},  ini{1.27032, 0.2130470}, ini{1.27611, 0.2130471}, ini{0.29683, 0.226328}};

  BOOST_CHECK(bc == cpx.get_boundaries());
  BOOST_CHECK(dc == cpx.get_dimensions());
  BOOST_CHECK(fc == cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(2, cpx.get_max_dimension());

  test_complex_is_usable_by_slicer(cpx);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(complex_simplex_tree_io, Fil, list_of_tested_variants) {
  using ST = Gudhi::Simplex_tree<Simplex_tree_options_multidimensional_filtration<Fil>>;
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using FC = typename Complex::Filtration_value_container;
  using BC = typename Complex::Boundary_container;
  using DC = typename Complex::Dimension_container;
  using ini = std::initializer_list<typename Fil::value_type>;
  // Will always be different from ST::Filtration_value
  using Fil2 = Multi_parameter_filtration_value<Flat_array_filtration<int>>;
  using Complex2 = Multi_parameter_filtered_complex<Fil2, I, D>;

  ST simplexTree;

  simplexTree.insert_simplex_and_subfaces({0, 1, 2}, ini{0, 3});
  simplexTree.insert_simplex_and_subfaces({1, 3}, ini{0, 4});
  simplexTree.insert_simplex_and_subfaces({4, 5}, ini{0, 6});
  simplexTree.insert_simplex_and_subfaces({3, 4, 5, 6}, ini{0, 5});
  simplexTree.insert_simplex_and_subfaces({2, 6}, ini{0, 7});
  simplexTree.insert_simplex_and_subfaces({3, 4}, ini{0, 8});
  simplexTree.insert_simplex_and_subfaces({0, 1, 2}, ini{0, 2});
  simplexTree.insert_simplex_and_subfaces({4, 5, 6}, ini{0, 4});
  simplexTree.insert_simplex_and_subfaces({2, 6}, ini{0, 1});
  simplexTree.insert_simplex_and_subfaces({1, 3}, ini{0, 8});

  auto cpx = build_complex_from_simplex_tree<Complex>(simplexTree);
  static_assert(std::is_same_v<decltype(cpx), Complex>);

  BC bc = {{},     {},     {},        {},           {},           {},           {},           {0, 1},
           {0, 2}, {1, 2}, {1, 3},    {2, 6},       {3, 4},       {3, 5},       {3, 6},       {4, 5},
           {4, 6}, {5, 6}, {7, 8, 9}, {12, 13, 15}, {12, 14, 16}, {13, 14, 17}, {15, 16, 17}, {19, 20, 21, 22}};
  DC dc = {0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3};
  FC fc = {ini{0, 2}, ini{0, 2}, ini{0, 1}, ini{0, 4}, ini{0, 4}, ini{0, 4}, ini{0, 1}, ini{0, 2},
           ini{0, 2}, ini{0, 2}, ini{0, 4}, ini{0, 1}, ini{0, 5}, ini{0, 5}, ini{0, 5}, ini{0, 4},
           ini{0, 4}, ini{0, 4}, ini{0, 2}, ini{0, 5}, ini{0, 5}, ini{0, 5}, ini{0, 4}, ini{0, 5}};

  BOOST_CHECK(bc == cpx.get_boundaries());
  BOOST_CHECK(dc == cpx.get_dimensions());
  BOOST_CHECK(fc == cpx.get_filtration_values());
  BOOST_CHECK_EQUAL(3, cpx.get_max_dimension());

  test_complex_is_usable_by_slicer(cpx);

  auto cpx2 = build_complex_from_simplex_tree<Complex2>(simplexTree);
  static_assert(std::is_same_v<decltype(cpx2), Complex2>);

  BOOST_CHECK(bc == cpx2.get_boundaries());
  BOOST_CHECK(dc == cpx2.get_dimensions());
  BOOST_CHECK_EQUAL(cpx.get_filtration_values().size(), cpx2.get_filtration_values().size());
  BOOST_CHECK_EQUAL(3, cpx2.get_max_dimension());
  test_complex_is_usable_by_slicer(cpx2);
}

template <class Fil>
Multi_parameter_filtered_complex<Fil, I, D> build_unordered_complex() {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using ini = std::initializer_list<typename Fil::value_type>;

  typename Complex::Boundary_container bc = {{2, 6}, {}, {1, 3}, {}, {}, {0}, {1, 4}};
  typename Complex::Dimension_container dc = {2, 0, 1, 0, 0, 3, 1};
  typename Complex::Filtration_value_container fc = {ini{3, 4, 5}, ini{0, 1, 2}, ini{0, 2, 2}, ini{0, 2, 1},
                                                     ini{1, 2, 3}, ini{6, 4, 5}, ini{1, 3, 3}};
  return Complex(bc, dc, fc);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(complex_build_permuted, Fil, list_of_tested_variants) {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using ini = std::initializer_list<typename Fil::value_type>;

  const Complex cpx = build_unordered_complex<Fil>();
  BOOST_CHECK(!cpx.is_ordered_by_dimension());

  typename Complex::Boundary_container bc = {{}, {}, {}, {0, 1}, {1, 2}, {3, 4}, {5}};
  typename Complex::Dimension_container dc = {0, 0, 0, 1, 1, 2, 3};
  typename Complex::Filtration_value_container fc = {ini{0, 2, 1}, ini{0, 1, 2}, ini{1, 2, 3}, ini{0, 2, 2},
                                                     ini{1, 3, 3}, ini{3, 4, 5}, ini{6, 4, 5}};

  // permutation computed from the dimension and the filtration values
  auto [sorted, perm] = build_permuted_complex(cpx);
  BOOST_CHECK_EQUAL(perm.size(), cpx.get_number_of_cycle_generators());
  BOOST_CHECK(sorted.is_ordered_by_dimension());
  BOOST_CHECK(sorted.get_boundaries() == bc);
  BOOST_CHECK(sorted.get_dimensions() == dc);
  BOOST_CHECK(sorted.get_filtration_values() == fc);
  BOOST_CHECK(sorted.num_parameters() == cpx.num_parameters());

  // the permutation is a permutation of all the indices
  std::vector<typename Complex::Index> sortedPerm = perm;
  std::sort(sortedPerm.begin(), sortedPerm.end());
  std::vector<typename Complex::Index> identity(perm.size());
  std::iota(identity.begin(), identity.end(), 0);
  BOOST_CHECK(sortedPerm == identity);

  // the original slicer is not modified
  BOOST_CHECK(!cpx.is_ordered_by_dimension());
  BOOST_CHECK_EQUAL(cpx.get_number_of_cycle_generators(), 7);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(complex_build_permuted_with_given_permutation, Fil, list_of_tested_variants) {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using ini = std::initializer_list<typename Fil::value_type>;

  const Complex cpx = build_unordered_complex<Fil>();
  auto [unused, perm] = build_permuted_complex(cpx);

  typename Complex::Boundary_container bc = {{}, {}, {}, {0, 1}, {1, 2}, {3, 4}, {5}};
  typename Complex::Dimension_container dc = {0, 0, 0, 1, 1, 2, 3};
  typename Complex::Filtration_value_container fc = {ini{0, 2, 1}, ini{0, 1, 2}, ini{1, 2, 3}, ini{0, 2, 2},
                                                     ini{1, 3, 3}, ini{3, 4, 5}, ini{6, 4, 5}};

  Complex sorted = build_permuted_complex(cpx, perm);
  test_complex_is_usable_by_slicer(sorted);
  BOOST_CHECK(sorted.is_ordered_by_dimension());
  BOOST_CHECK(sorted.get_boundaries() == bc);
  BOOST_CHECK(sorted.get_dimensions() == dc);
  BOOST_CHECK(sorted.get_filtration_values() == fc);
  BOOST_CHECK(!cpx.is_ordered_by_dimension());  // input untouched

  // id permutation
  std::vector<typename Complex::Index> id(cpx.get_number_of_cycle_generators());
  std::iota(id.begin(), id.end(), 0);
  Complex same = build_permuted_complex(cpx, id);
  BOOST_CHECK(same.get_boundaries() == cpx.get_boundaries());
  BOOST_CHECK(same.get_dimensions() == cpx.get_dimensions());
  BOOST_CHECK(same.get_filtration_values() ==
              cpx.get_filtration_values());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(complex_coarsen_on_grid, Fil, list_of_tested_variants) {
  using ini = std::initializer_list<std::int32_t>;

  auto [sorted, perm] = build_permuted_complex(build_unordered_complex<Fil>());
  std::vector<std::vector<typename Fil::value_type>> grid = {{0, 2, 4, 8}, {0, 3, 6, 9}, {0, 4, 8, 16}};

  auto coarse = build_complex_coarsen_on_grid(sorted, grid);

  using Coarse_complex = decltype(coarse);
  static_assert(std::is_same_v<typename Coarse_complex::Filtration_value::value_type, std::int32_t>);

  typename Coarse_complex::Filtration_value_container expected = {
      ini{0, 1, 0}, ini{0, 0, 1}, ini{1, 1, 1}, ini{0, 1, 1}, ini{1, 1, 1}, ini{2, 1, 1}, ini{3, 1, 1}};
  BOOST_CHECK(coarse.get_filtration_values() == expected);
  BOOST_CHECK(coarse.get_boundaries() == sorted.get_boundaries());
  BOOST_CHECK(coarse.get_dimensions() == sorted.get_dimensions());
  BOOST_CHECK_EQUAL(coarse.num_parameters(), 3);
  BOOST_CHECK_EQUAL(coarse.get_number_of_cycle_generators(), sorted.get_number_of_cycle_generators());
  test_complex_is_usable_by_slicer(coarse);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(complex_from_projective_cover_kernel, Fil, list_of_tested_variants) {
  using Complex = Multi_parameter_filtered_complex<Fil, I, D>;
  using ini = std::initializer_list<typename Fil::value_type>;

  // 2 vertices and an edge (cells of same dimension in co-lexicographic order)
  const Complex cpx({{}, {}, {0, 1}}, {0, 0, 1}, {ini{1, 0}, ini{0, 1}, ini{1, 1}});

  Complex fromKernel = build_slicer_from_projective_cover_kernel(cpx, 0);
  Complex expected = Projective_cover_kernel(cpx, 0).create_complex();

  BOOST_CHECK(fromKernel.get_boundaries() == expected.get_boundaries());
  BOOST_CHECK(fromKernel.get_dimensions() == expected.get_dimensions());
  BOOST_CHECK(fromKernel.get_filtration_values() == expected.get_filtration_values());
  BOOST_CHECK_EQUAL(fromKernel.num_parameters(), cpx.num_parameters());
  // the original complex is not modified
  BOOST_CHECK_EQUAL(cpx.get_number_of_cycle_generators(), 3);
}
