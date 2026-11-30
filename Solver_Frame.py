#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 14 14:34:19 2021

@author: kendrick
"""

import math
import numpy as np
from Assembly_Frame import LocalStiffnessAssemblyFrame

# compute unknown displacements 
def ComputeDisplacements(K, F, n_unknowns):
    # extract submatrix of unknowns
    K11 = K[0:n_unknowns,0:n_unknowns]
    F1 = F[0:n_unknowns]
    
    d = np.linalg.solve(K11,F1)
    
    return d

# postprocess the forces at known displacement nodes
def PostprocessReactions(K, d, F, n_unknowns, nodes):
    F = np.matmul(K[n_unknowns:,0:n_unknowns], d)
    
    # Postprocess the reactions
    for node in nodes:
        if node.xidx >= n_unknowns:
            node.AddReactionXForce(F[node.xidx-n_unknowns][0] - node.xforce_external)
        if node.yidx >= n_unknowns:
            node.AddReactionYForce(F[node.yidx-n_unknowns][0] - node.yforce_external)
        if node.midx >= n_unknowns:
            node.AddReactionZForce(F[node.midx-n_unknowns][0] - node.moment_external)

    return F

# determine internal member loads
def ComputeMemberForces(bars):
    for i in range(0,len(bars)):
        bar = bars[i]
        if(bar.elem_type=="truss"):
            start_node = bar.init_node
            end_node = bar.end_node
            [lambda_x, lambda_y] = bar.LambdaTerms()
            L = bar.Length()
            lambda_mat = np.array([[-lambda_x, -lambda_y, lambda_x, lambda_y]])
            disp_mat = np.array([[start_node.xdisp],[start_node.ydisp],[end_node.xdisp],[end_node.ydisp]])
            force = (bar.A * bar.E / L) * lambda_mat.dot(disp_mat)
            # the above is a 1x1 matrix. Extract out the value of this matrix
            bar.SetFarAxialLoad(force[0][0])
            bar.SetNearAxialLoad(-force[0][0])
        elif (bar.elem_type=="frame"):
            start_node = bar.init_node
            end_node = bar.end_node
            [lambda_x, lambda_y] = bar.LambdaTerms()
            L = bar.Length()
            
            transformation_matrix = np.array([[lambda_x,lambda_y,0,0,0,0],
                                              [-lambda_y,lambda_x,0,0,0,0],
                                              [0,0,1,0,0,0],
                                              [0,0,0,lambda_x,lambda_y,0],
                                              [0,0,0,-lambda_y,lambda_x,0],
                                              [0,0,0,0,0,1]])
            local_stiffness = LocalStiffnessAssemblyFrame(bar)
            disp_mat = np.array([[start_node.xdisp],
                                 [start_node.ydisp],
                                 [start_node.zdisp],
                                 [end_node.xdisp],
                                 [end_node.ydisp],
                                 [end_node.zdisp]])
            
            internal_forces = (transformation_matrix.dot(local_stiffness)).dot(disp_mat)
            
            bar.SetNearAxialLoad(internal_forces[0][0])
            bar.SetNearShearLoad(internal_forces[1][0])
            bar.SetNearMomentLoad(internal_forces[2][0])
            bar.SetFarAxialLoad(internal_forces[3][0])
            bar.SetFarShearLoad(internal_forces[4][0])
            bar.SetFarMomentLoad(internal_forces[5][0])

    
