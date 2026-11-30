#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unit tests for the frame element stiffness matrix that you complete in
LocalStiffnessAssemblyFrame (Assembly_Frame.py).

Run from the folder that holds the Python files:
    python3 Assembly_Frame_Testing.py

The tests solve Example_16_18_Intermediate_Loading.csv (kN, m), the frame that
Main_Frame.py runs, with the same steps as PlaneFrameStiffness in
Main_Frame.py. Member 0 runs from node 0 at (0, 0) to node 1 at (3, 4), and
member 1 from node 1 to node 2 at (7, 4); both have A = 0.02 m^2,
I = 0.00035 m^4 and E = 200,000,000 kN/m^2. Until LocalStiffnessAssemblyFrame
is complete, every test fails.
"""

import unittest

import numpy as np

from ImportCSVData_Frame import LoadData
from DoFIndexing_Frame import EstablishGlobalDOFNum
from DoFIndexing_Frame import StoreNodeDisplacements
from Assembly_Frame import AssembleStiffness
from Assembly_Frame import DefineForces
from Assembly_Frame import LocalStiffnessAssemblyFrame
from Solver_Frame import ComputeDisplacements
from Solver_Frame import PostprocessReactions
from Solver_Frame import ComputeMemberForces

EXAMPLE = "Example_16_18_Intermediate_Loading.csv"

# Element stiffness matrices in global coordinates (kN, m, rad), ordered
# [x, y, rotation] at the near node, then the same at the far node
MEMBER_0_STIFFNESS = [[ 292300.8,  380774.4, -13440.0, -292300.8, -380774.4, -13440.0],
                      [ 380774.4,  514419.2,  10080.0, -380774.4, -514419.2,  10080.0],
                      [ -13440.0,   10080.0,  56000.0,   13440.0,  -10080.0,  28000.0],
                      [-292300.8, -380774.4,  13440.0,  292300.8,  380774.4,  13440.0],
                      [-380774.4, -514419.2, -10080.0,  380774.4,  514419.2, -10080.0],
                      [ -13440.0,   10080.0,  28000.0,   13440.0,  -10080.0,  56000.0]]
MEMBER_1_STIFFNESS = [[ 1000000.0,      0.0,      0.0, -1000000.0,      0.0,      0.0],
                      [       0.0,  13125.0,  26250.0,        0.0, -13125.0,  26250.0],
                      [       0.0,  26250.0,  70000.0,        0.0, -26250.0,  35000.0],
                      [-1000000.0,      0.0,      0.0,  1000000.0,      0.0,      0.0],
                      [       0.0, -13125.0, -26250.0,        0.0,  13125.0, -26250.0],
                      [       0.0,  26250.0,  35000.0,        0.0, -26250.0,  70000.0]]


# The steps of PlaneFrameStiffness in Main_Frame.py, without the printing
def SolveFrame(input_geometry):
    [nodes, bars] = LoadData(input_geometry)
    [n_unknowns, n_knowns] = EstablishGlobalDOFNum(nodes)
    n_matrix = n_unknowns + n_knowns
    K = AssembleStiffness(bars, n_matrix)
    F = DefineForces(nodes, n_matrix)
    d = ComputeDisplacements(K, F, n_unknowns)
    StoreNodeDisplacements(nodes, d, n_unknowns)
    PostprocessReactions(K, d, F, n_unknowns, nodes)
    ComputeMemberForces(bars)
    return [nodes, bars, K]


class TestFrameStiffnessOperations(unittest.TestCase):

    def Solve(self):
        try:
            return SolveFrame(EXAMPLE)
        except Exception as err:
            self.fail("Solving " + EXAMPLE + " failed (" + type(err).__name__ + ": " + str(err)
                      + "). Is LocalStiffnessAssemblyFrame complete?")

    def MemberStiffness(self, bar_idx):
        [nodes, bars] = LoadData(EXAMPLE)
        EstablishGlobalDOFNum(nodes)
        k = LocalStiffnessAssemblyFrame(bars[bar_idx])
        self.assertIsNotNone(k, "LocalStiffnessAssemblyFrame returned nothing; complete the function")
        k = np.array(k, dtype=float)
        self.assertEqual((6, 6), k.shape, "A frame element stiffness matrix is 6x6")
        return k

    def assertMatrixAlmostEqual(self, expected, actual):
        expected = np.array(expected)
        tolerance = 1e-6 * np.max(np.abs(expected))
        for i in range(0, 6):
            for j in range(0, 6):
                self.assertAlmostEqual(expected[i, j], actual[i, j], delta=tolerance,
                                       msg="entry [" + str(i) + "," + str(j) + "]")

    def test_Inclined_Member_Stiffness(self):
        k = self.MemberStiffness(0)
        self.assertMatrixAlmostEqual(MEMBER_0_STIFFNESS, k)

    def test_Horizontal_Member_Stiffness(self):
        k = self.MemberStiffness(1)
        self.assertMatrixAlmostEqual(MEMBER_1_STIFFNESS, k)

    def test_Member_Stiffness_Symmetry(self):
        for bar_idx in (0, 1):
            k = self.MemberStiffness(bar_idx)
            tolerance = 1e-9 * np.max(np.abs(k))
            self.assertTrue(np.allclose(k, k.T, rtol=0, atol=tolerance),
                            "The stiffness matrix of member " + str(bar_idx) + " is not symmetric")

    def test_Example_16_18_Displacements(self):
        [nodes, bars, K] = self.Solve()
        # displacements in m and rotations in rad, to within 0.01%
        expected = [(nodes[0].zdisp, -6.028828961e-04),
                    (nodes[1].xdisp,  5.650059938e-05),
                    (nodes[1].ydisp, -1.160594753e-04),
                    (nodes[1].zdisp,  2.440069506e-04),
                    (nodes[2].zdisp,  6.437597080e-05)]
        for actual, value in expected:
            self.assertAlmostEqual(value, actual, delta=1e-4 * abs(value))

    def test_Example_16_18_Reactions(self):
        [nodes, bars, K] = self.Solve()
        decimal_place = 3
        # reactions in kN
        self.assertAlmostEqual( 32.50060, nodes[0].xforce_reaction, decimal_place)
        self.assertAlmostEqual( 34.57177, nodes[0].yforce_reaction, decimal_place)
        self.assertAlmostEqual(-56.50060, nodes[2].xforce_reaction, decimal_place)
        self.assertAlmostEqual( -6.57177, nodes[2].yforce_reaction, decimal_place)

    def test_Example_16_18_Member_Forces(self):
        [nodes, bars, K] = self.Solve()
        decimal_place = 3
        # member end forces in local coordinates (kN, kN-m)
        self.assertAlmostEqual( 47.15778, bars[0].near_axial_load, decimal_place)
        self.assertAlmostEqual( -5.25742, bars[0].near_shear_load, decimal_place)
        self.assertAlmostEqual(-25.00000, bars[0].near_moment_load, decimal_place)
        self.assertAlmostEqual( -1.28708, bars[0].far_moment_load, decimal_place)
        self.assertAlmostEqual( 56.50060, bars[1].near_axial_load, decimal_place)
        self.assertAlmostEqual(  6.57177, bars[1].near_shear_load, decimal_place)
        self.assertAlmostEqual( 16.28708, bars[1].near_moment_load, decimal_place)
        self.assertAlmostEqual( 10.00000, bars[1].far_moment_load, decimal_place)


if __name__ == '__main__':
    unittest.main()
