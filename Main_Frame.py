#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 14 08:51:30 2021

@author: kendrick
"""

import math

from ImportCSVData_Frame import LoadData
from DoFIndexing_Frame import EstablishGlobalDOFNum
from DoFIndexing_Frame import StoreNodeDisplacements
from Assembly_Frame import AssembleStiffness
from Assembly_Frame import DefineForces
from Solver_Frame import ComputeDisplacements
from Solver_Frame import PostprocessReactions
from Solver_Frame import ComputeMemberForces

import Plotting_Frame

def PlaneFrameStiffness( input_geometry):
    
    # load the input data
    [nodes, bars] = LoadData(input_geometry)
        
    # Uncomment this to visualize your truss nodes
    # Comment again to stop visualizing
    # Plotting_Frame.PlotStructureData(nodes,bars,"index")
    
    # determine the degrees of freedom
    [n_unknowns,n_knowns] = EstablishGlobalDOFNum(nodes)
    n_matrix = n_unknowns + n_knowns
    
    # assemble the stiffness matrix
    K = AssembleStiffness(bars,n_matrix)
    
    # define the forces acting on the nodes
    F = DefineForces(nodes,n_matrix)
    
    # Compute the unknown displacements
    d = ComputeDisplacements(K, F, n_unknowns)

    # Store the node displacements
    StoreNodeDisplacements(nodes, d, n_unknowns)
    
    # Compute the unknown reactions
    F = PostprocessReactions(K, d, F, n_unknowns, nodes)

    # Compute internal member loads
    ComputeMemberForces(bars)
    
    
    # print("The stiffness matrix is: \n", K)
    # print("The unknown displacements are: \n", d)
    # print("The unknown reaction forces are: \n", F)
    
    # output data for sanity check
    for node in nodes:
        node.Print()
    for bar in bars:
        bar.Print()

# Run the plane truss function 
PlaneFrameStiffness('Example_16_18_Intermediate_Loading.csv')