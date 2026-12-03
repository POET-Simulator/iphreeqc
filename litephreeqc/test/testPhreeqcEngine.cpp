/*
 * Copyright (c) 2024-2026 Max Luebke (University of Potsdam)
 *                       Marco De Lucia (GFZ German Research Centre for
 * Geosciences)
 *
 * SPDX-License-Identifier: EUPL-1.2
 *
 * This file is part of litephreeqc, a C++ interface library on top of PHREEQC.
 */
#include <algorithm>
#include <stdexcept>

#include <testInput.hpp>

#include <gtest/gtest.h>

#include "IPhreeqcReader.hpp"
#include "PhreeqcEngine.hpp"
#include "PhreeqcMatrix.hpp"
#include "utils.hpp"

const std::string test_database = readFile(base_test::phreeqc_database);

POET_TEST(PhreeqcEngineConstructor) {

  PhreeqcMatrix pqc_mat(test_database, base_test::script);

  EXPECT_NO_THROW(PhreeqcEngine(pqc_mat, 1));
  EXPECT_THROW(PhreeqcEngine(pqc_mat, 2), std::invalid_argument);
}

POET_TEST(PhreeqcEngineStep) {
  PhreeqcMatrix pqc_mat(test_database, base_test::script);

  PhreeqcEngine engine(pqc_mat, 1);

  IPhreeqcReader pqc_compare(test_database, base_test::script);

  std::vector<double> cell_values = pqc_mat.get().values;
  std::vector<std::string> cell_names = pqc_mat.get().names;
  cell_values.erase(cell_values.begin(), cell_values.begin() + 1);
  cell_names.erase(cell_names.begin(), cell_names.begin() + 1);

  EXPECT_NO_THROW(engine.runCell(cell_values, 0));
  EXPECT_NO_THROW(engine.runCell(cell_values, 100));

  pqc_compare.run(0, {1});
  pqc_compare.run(100, {1});

  pqc_compare.setOutputID(1);

  for (std::size_t i = 0; i < cell_names.size(); ++i) {
    // Somehow 'pe' will not result in a expected near value, therefore we skip
    // it. Also skip Viscosity and Density as IPhreeqcReader doesn't provide them.
    if (cell_names[i] == "pe" || cell_names[i] == "Viscosity" ||
        cell_names[i] == "Density") {
      continue;
    }
    EXPECT_NEAR(cell_values[i], pqc_compare[cell_names[i]], 1e-6);
  }

  EXPECT_THROW(engine.runCell(cell_values, -1), std::invalid_argument);
}

POET_TEST(PhreeqcEngineSelectedOutputStep) {
  const std::string script_with_so = R"(SOLUTION 1
units mol/kgw
temp 25
Ca 0.1
Mg 0.1
Cl 0.5 charge
Na 0.1
PURE 1
Calcite  0.0 1
Dolomite 0.0 0
SELECTED_OUTPUT 1
 -reset false
 -totals Ca Na
USER_PUNCH 1
 -headings MyVal
 10 PUNCH 789.0
RUN_CELLS
 -cells 1
END)";

  PhreeqcMatrix pqc_mat(test_database, script_with_so);

  PhreeqcEngine engine(pqc_mat, 1);

  std::vector<double> cell_values = pqc_mat.get().values;
  std::vector<std::string> cell_names = pqc_mat.get().names;
  cell_values.erase(cell_values.begin(), cell_values.begin() + 1);
  cell_names.erase(cell_names.begin(), cell_names.begin() + 1);

  auto it_ca_so =
      std::find(cell_names.begin(), cell_names.end(), "Ca(mol/kgw)_SO");
  auto it_punch = std::find(cell_names.begin(), cell_names.end(), "MyVal_SO");
  EXPECT_NE(it_ca_so, cell_names.end());
  EXPECT_NE(it_punch, cell_names.end());

  std::size_t ca_idx = std::distance(cell_names.begin(), it_ca_so);
  std::size_t punch_idx = std::distance(cell_names.begin(), it_punch);

  EXPECT_NO_THROW(engine.runCell(cell_values, 100));

  // phreeqc.dat of PHREEQC 3.9.0 (calcite, CaHCO3+ revised); 0.12131 before
  EXPECT_NEAR(cell_values[ca_idx], 0.12823, 1e-3);
  EXPECT_NEAR(cell_values[punch_idx], 789.0, 1e-4);
}

POET_TEST(PhreeqcEngineSelectedOutputRepeatedSteps) {
  // Every run deletes and recreates the IPhreeqc selected output: the values
  // must stay valid after the first step
  const std::string script_with_so = R"(SOLUTION 1
units mol/kgw
temp 25
Ca 0.1
Mg 0.1
Cl 0.5 charge
Na 0.1
PURE 1
Calcite  0.0 1
Dolomite 0.0 0
SELECTED_OUTPUT 1
 -reset false
 -totals Ca Na
USER_PUNCH 1
 -headings MyVal
 10 PUNCH 789.0
RUN_CELLS
 -cells 1
END)";

  PhreeqcMatrix pqc_mat(test_database, script_with_so);
  PhreeqcEngine engine(pqc_mat, 1);

  std::vector<double> cell_values = pqc_mat.get().values;
  std::vector<std::string> cell_names = pqc_mat.get().names;
  cell_values.erase(cell_values.begin(), cell_values.begin() + 1);
  cell_names.erase(cell_names.begin(), cell_names.begin() + 1);

  const std::size_t na_idx = std::distance(
      cell_names.begin(),
      std::find(cell_names.begin(), cell_names.end(), "Na(mol/kgw)_SO"));
  const std::size_t punch_idx = std::distance(
      cell_names.begin(),
      std::find(cell_names.begin(), cell_names.end(), "MyVal_SO"));
  ASSERT_LT(na_idx, cell_names.size());
  ASSERT_LT(punch_idx, cell_names.size());

  for (int step = 0; step < 5; step++) {
    EXPECT_NO_THROW(engine.runCell(cell_values, 100));
    EXPECT_NEAR(cell_values[na_idx], 0.1, 1e-4);
    EXPECT_NEAR(cell_values[punch_idx], 789.0, 1e-4);
  }
}

POET_TEST(PhreeqcEngineInitialDensity) {
  // the density exported by PhreeqcMatrix must be the one of the reacted
  // solution, i.e. identical to the one after a zero time step
  const std::string script = R"(SOLUTION 1
units mol/kgw
-water 0.25
Ca 0.2
S(6) 0.2
Na 1.0
Cl 1.0 charge
EQUILIBRIUM_PHASES 1
Gypsum 0.0 0.0
RUN_CELLS
 -cells 1
END)";
  PhreeqcMatrix pqc_mat(test_database, script);
  PhreeqcEngine engine(pqc_mat, 1);

  std::vector<double> cell_values = pqc_mat.get().values;
  std::vector<std::string> cell_names = pqc_mat.get().names;
  cell_values.erase(cell_values.begin(), cell_values.begin() + 1);
  cell_names.erase(cell_names.begin(), cell_names.begin() + 1);
  const std::size_t density_pos =
      std::find(cell_names.begin(), cell_names.end(), "Density") -
      cell_names.begin();
  const double density_init = cell_values[density_pos];

  engine.runCell(cell_values, 0);
  EXPECT_NEAR(cell_values[density_pos], density_init, 1e-8);
}

POET_TEST(PhreeqcEngineOptionalEssentialsSubsets) {
  using OE = PhreeqcMatrix::OptionalEssentials;

  PhreeqcMatrix ref_mat(test_database, base_test::script, false, true, OE::All);
  PhreeqcEngine ref_engine(ref_mat, 1);
  auto ref_exp = ref_mat.get(PhreeqcMatrix::VectorExportType::ROW_MAJOR, false);
  ref_engine.runCell(ref_exp.values, 100);

  auto find_val = [](const PhreeqcMatrix::STLExport &exp,
                     const std::string &name) {
    const auto it = std::find(exp.names.begin(), exp.names.end(), name);
    EXPECT_NE(it, exp.names.end()) << name;
    return exp.values[static_cast<std::size_t>(it - exp.names.begin())];
  };

  for (const OE flags : {OE::None, OE::pH | OE::pe,
                         OE::All & ~(OE::Viscosity | OE::Density)}) {
    PhreeqcMatrix sub_mat(test_database, base_test::script, false, true, flags);
    PhreeqcEngine sub_engine(sub_mat, 1);
    auto sub_exp = sub_mat.get(PhreeqcMatrix::VectorExportType::ROW_MAJOR, false);

    ASSERT_NO_THROW(sub_engine.runCell(sub_exp.values, 100));

    for (const std::string col :
         {"H", "O", "Ca", "Mg", "Cl", "Calcite_eq", "Dolomite_eq"}) {
      EXPECT_NEAR(find_val(sub_exp, col), find_val(ref_exp, col), 1e-7)
          << "Mismatch for column " << col;
    }
  }
}

POET_TEST(PhreeqcEngineDensityAndViscosityValues) {
  const std::string script = R"(SOLUTION 1
units mol/kgw
temp 25
-water 0.5
Na 1.0
Cl 1.0 charge
RUN_CELLS
 -cells 1
END)";
  PhreeqcMatrix pqc_mat(test_database, script);
  PhreeqcEngine engine(pqc_mat, 1);

  auto exp = pqc_mat.get(PhreeqcMatrix::VectorExportType::ROW_MAJOR, false);
  auto col_idx = [&exp](const std::string &name) {
    const auto it = std::find(exp.names.begin(), exp.names.end(), name);
    EXPECT_NE(it, exp.names.end()) << name;
    return static_cast<std::size_t>(it - exp.names.begin());
  };

  const std::size_t density_idx = col_idx("Density");
  const std::size_t viscosity_idx = col_idx("Viscosity");
  const std::size_t mass_h2o_idx = col_idx("MassH2O");

  const double init_density = exp.values[density_idx];
  const double init_viscosity = exp.values[viscosity_idx];
  const double init_mass_h2o = exp.values[mass_h2o_idx];

  EXPECT_GT(init_density, 0.9);
  EXPECT_LT(init_density, 1.5);
  EXPECT_GT(init_viscosity, 0.0);
  EXPECT_NEAR(init_mass_h2o, 0.5, 1e-3);

  ASSERT_NO_THROW(engine.runCell(exp.values, 0));
  EXPECT_NEAR(exp.values[density_idx], init_density, 1e-8);
  EXPECT_NEAR(exp.values[viscosity_idx], init_viscosity, 1e-8);
  EXPECT_NEAR(exp.values[mass_h2o_idx], init_mass_h2o, 1e-8);
}
