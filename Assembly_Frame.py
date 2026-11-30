#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 14 11:25:01 2021

@author: kendrick
"""

import math
import numpy as np
import sys

# local stiffness matrix for a truss or frame element
def LocalStiffnessAssembly(bar):
    local_stiffness = []
    if(bar.elem_type=="truss"):
        local_stiffness = LocalStiffnessAssemblyTruss(bar)
    elif(bar.elem_type=="frame"):
        local_stiffness = LocalStiffnessAssemblyFrame(bar)
    else:
        print("Local element stiffness matrices are not yet defined for elements of type ", bar.elem_type)
        sys.exit()
    
    return local_stiffness

# local stiffness matrix for a truss
def LocalStiffnessAssemblyTruss(bar):
    # create matrix of zeros to populate
    local_stiffness = np.zeros([4,4])

    # terms used in the stiffness matrix
    A = bar.A
    E = bar.E
    L = bar.Length()
    
    # transformation from local to global coordinate system
    [lambdax, lambday] = bar.LambdaTerms()
        
    # fill the upper-right triangle of the matrix
    local_stiffness[0,0] = (A*E/L * lambdax**2)
    local_stiffness[0,1] = A*E/L * lambdax * lambday
    local_stiffness[0,2] = -local_stiffness[0,0]
    local_stiffness[0,3] = -local_stiffness[0,1]
    local_stiffness[1,1] = (A*E/L * lambday**2 )
    local_stiffness[1,2] = -local_stiffness[0,1]
    local_stiffness[1,3] = -local_stiffness[1,1]
    local_stiffness[2,2] = local_stiffness[0,0]
    local_stiffness[2,3] = local_stiffness[0,1]
    local_stiffness[3,3] = local_stiffness[1,1]
    
    # make symmetric (fill in the rest)
    for i in range(0,4):
        for j in range(i+1,4):
            local_stiffness[j,i] = local_stiffness[i,j]
            
    return local_stiffness

# local element stiffness matrix for a frame element
def LocalStiffnessAssemblyFrame(beam):
    local_stiffness = np.zeros([6,6])

    # terms used in the stiffness matrix
    A = beam.A
    E = beam.E
    I = beam.I
    L = beam.Length()

    # transformation from local to global coordinate system
    [lambdax, lambday] = beam.LambdaTerms()

    # fill the upper-right triangle of the matrix
    local_stiffness[0,0] = A*E/L * lambdax**2 + 12*E*I/L**3 * lambday**2
    local_stiffness[0,1] = (A*E/L - 12*E*I/L**3) * lambdax * lambday
    local_stiffness[0,2] = -6*E*I/L**2 * lambday
    local_stiffness[0,3] = -local_stiffness[0,0]
    local_stiffness[0,4] = -local_stiffness[0,1]
    local_stiffness[0,5] = local_stiffness[0,2]

    local_stiffness[1,1] = A*E/L * lambday**2 + 12*E*I/L**3 * lambdax**2
    local_stiffness[1,2] = 6*E*I/L**2 * lambdax
    local_stiffness[1,3] = -local_stiffness[0,1]
    local_stiffness[1,4] = -local_stiffness[1,1]
    local_stiffness[1,5] = local_stiffness[1,2]

    local_stiffness[2,2] = 4*E*I/L
    local_stiffness[2,3] = -local_stiffness[0,2]
    local_stiffness[2,4] = -local_stiffness[1,2]
    local_stiffness[2,5] = 2*E*I/L

    local_stiffness[3,3] = local_stiffness[0,0]
    local_stiffness[3,4] = local_stiffness[0,1]
    local_stiffness[3,5] = -local_stiffness[0,2]

    local_stiffness[4,4] = local_stiffness[1,1]
    local_stiffness[4,5] = -local_stiffness[1,2]

    local_stiffness[5,5] = local_stiffness[2,2]

    # make symmetric (fill in the rest)
    for i in range(0,6):
        for j in range(i+1,6):
            local_stiffness[j,i] = local_stiffness[i,j]

    return local_stiffness
    

# transform from local stiffness indices to global stiffness indices
def LocalToGlobalIndexing(bar):
    idxs = []
    
    if(bar.elem_type=="truss"):
        idxs.append(bar.init_node.xidx)
        idxs.append(bar.init_node.yidx)
        
        idxs.append(bar.end_node.xidx)
        idxs.append(bar.end_node.yidx)
    elif(bar.elem_type=="frame"):
        idxs.append(bar.init_node.xidx)
        idxs.append(bar.init_node.yidx)
        idxs.append(bar.init_node.midx)
        
        idxs.append(bar.end_node.xidx)
        idxs.append(bar.end_node.yidx)
        idxs.append(bar.end_node.midx)
    else:
        print("Local element stiffness matrices are not yet defined for elements of type ", bar.elem_type)
        sys.exit()
    
    return idxs

# Assemble the global stiffness matrix
def AssembleStiffness(bars, n_matrix):
    # this is not efficient and will have lots of zeros generally
    K = np.zeros([n_matrix,n_matrix])
    # iterate through each beam to find local contributions
    for bar in bars:
        # compute the local stiffness information
        k = LocalStiffnessAssembly(bar)
        
        # convert between local and global indexing
        loc_to_glob = LocalToGlobalIndexing(bar)
        
        # again, not efficient
        for i in range(0,len(loc_to_glob)):
            a = loc_to_glob[i]
            for j in range(0,len(loc_to_glob)):
                b = loc_to_glob[j]
                K[a,b] += k[i,j]
                
    return K


# Define global force vectors... some of these will be erroneously populated
#   if the boundary conditions are fixed
def DefineForces(nodes, n_matrix):
    # the force vector (of known applied forces)
    F = np.zeros([n_matrix,1])
    
    for node in nodes:
        F[node.xidx] += node.xforce_external
        F[node.yidx] += node.yforce_external
        if(node.accepts_moment):
            F[node.midx] += node.moment_external
    
    return F
