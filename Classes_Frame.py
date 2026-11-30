#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 14 11:10:25 2021

@author: kendrick
"""
import math
import sys

# Node member information
class Node:
    
    def __init__(self, idx, list_idx):
        # index of the node for this program
        self.idx = idx
        # index of the node in the CSV file
        self.__list_idx = list_idx
        self.location = []
        self.constraint = 'none'
        self.xforce_external = 0
        self.yforce_external = 0
        self.moment_external = 0
        self.xforce_reaction = float("NAN")
        self.yforce_reaction = float("NAN")
        self.moment_reaction = float("NAN")
        self.xdisp = math.nan
        self.ydisp = math.nan
        self.zdisp = math.nan
        self.bars = []
        self.xidx = -1
        self.yidx = -1
        self.midx = -1
        self.accepts_moment = True
                       
    def AddLocation(self, location):
        self.location = location
        
    def AddConstraint(self, constraint):
        self.constraint = constraint
    
    def AddExternalXForce(self, xforce):
        self.xforce_external = xforce
        
    def AddExternalYForce(self, yforce):
        self.yforce_external = yforce
        
    def AddExternalZMoment(self, zmoment):
        self.moment_external = zmoment
            
    def AddReactionXForce(self, xforce):
        if(0 in self.ConstraintType()):
            self.xforce_reaction = xforce
        else:
            sys.exit("Cannot append reaction force in x when constraint %s cannot support it" % self.constraint)
        
    def AddReactionYForce(self, yforce):
        if(1 in self.ConstraintType()):
            self.yforce_reaction = yforce
        else:
            sys.exit("Cannot append reaction force in y when constraint %s cannot support it" % self.constraint)

    def AddReactionZForce(self, moment):
        if(2 in self.ConstraintType()):
            self.moment_reaction = moment
        else:
            sys.exit("Cannot append reaction force in z when constraint %s cannot support it" % self.constraint)

    def SetXDisplacement(self, xdisp):
        self.xdisp = xdisp
            
    def SetYDisplacement(self, ydisp):
        self.ydisp = ydisp
        
    def SetZDisplacment(self, zdisp):
        self.zdisp = zdisp

    def AppendToBars(self, beam):
        self.bars.append(beam)
        
    # Used in converting CSV to Python input
    # Don't use this unless you know what you are doing
    def GetNodeListIdx(self):
        return self.__list_idx
    
    def SetXIdx(self, idx):
        self.xidx = idx
        
    def SetYIdx(self, idx):
        self.yidx = idx
       
    def SetMomentIdx(self, idx):
        self.midx = idx
        
    def SetNoMoment(self):
        self.accepts_moment = False
        
    def ConstraintType(self):
        # -1 if incompatible, 0 if x, 1 if y, 2 if moment
        if(self.constraint.lower() == 'none' or self.constraint.lower() == ''):
            return []
        elif(self.constraint.lower() == 'xdisp' or \
             self.constraint.lower() == 'roller_no_xdisp'):
            return [0]
        elif(self.constraint.lower() == 'ydisp' or 
             self.constraint.lower() == 'roller_no_ydisp'):
            return [1]
        elif(self.constraint.lower() == 'adisp'):
            return [-1] # cannot operate in generic frame of reference at the moment
        elif(self.constraint.lower() == 'moment'):
            return [2]
        elif(self.constraint.lower() == 'pin'):
            return [0, 1]
        elif(self.constraint.lower() == 'xdispmoment'):
            return [0, 2]
        elif(self.constraint.lower() == 'ydispmoment'):
             return [1, 2]
        elif(self.constraint.lower() == 'adispmoment'):
            return [-1, 2]
        elif(self.constraint.lower() == 'fixed'):
            return [0, 1, 2]
        else: # the current constraint type is not defined
            return [-1]
    
    def Print(self):
        print('NodeIdx = ', self.idx)
        # print('ListIdx = ', self.list_idx)
        print('Location = ', self.location)
        print('Constraint = ', self.constraint)
        print('Applied X Force = ', self.xforce_external)
        print('Applied Y Force = ', self.yforce_external)
        print('Applied Moment = ', self.moment_external)
        if(0 in self.ConstraintType()):
            print('X Reaction = ', self.xforce_reaction)
        if(1 in self.ConstraintType()):
            print('Y Reaction = ', self.yforce_reaction)
        if(2 in self.ConstraintType()):
            print('Moment Reaction = ',self.moment_reaction)        
        # print('Unknown X Index = ', self.xidx)
        # print('Unknown Y Index = ', self.yidx)
        print('Disp X = ', self.xdisp)
        print('Disp Y = ', self.ydisp)
        if self.accepts_moment:
            print('Disp Z = ', self.zdisp )
        print('')

# Beam member information
class Bar:
    
    def __init__(self, idx):
        self.idx = idx
        self.E = 0
        self.I = 0
        self.A = 0
        self.__init_node_list_idx = -1
        self.__end_node_list_idx = -1
        self.init_node = Node(-1,-1)
        self.end_node = Node(-1,-1)
        self.elem_type = "none"
        self.near_axial_load = float("NAN")
        self.far_axial_load = float("NAN")
        self.near_shear_load = float("NAN")
        self.far_shear_load = float("NAN")
        self.near_moment_load = float("NAN")
        self.far_moment_load = float("NAN")
        
    # length of the beam
    def Length(self):
        init_location = self.init_node.location
        end_location = self.end_node.location
        
        deltax = end_location[0] - init_location[0]
        deltay = end_location[1] - init_location[1]
        
        beam_len = math.sqrt(deltax**2 + deltay**2)
        return beam_len

    # midpoint of the beam (used by the grading scripts to arrange members)
    def GetMidpoint(self):
        return [(self.init_node.location[i] + self.end_node.location[i])/2
                for i in range(0,len(self.init_node.location))]

    # transformation terms from local beam coordinate system to global x, y 
    #   coordinate system
    def LambdaTerms(self):
        init_location = self.init_node.location
        end_location = self.end_node.location
        
        deltax = end_location[0] - init_location[0]
        deltay = end_location[1] - init_location[1]
        
        bar_len = self.Length()
        
        lambdax = deltax / bar_len
        lambday = deltay / bar_len
        
        return [lambdax, lambday]
    
    # For inputing from CSV files
    # Do not use unless you know what you are doing
    def AddNodeListIdxs(self, list_idxs):
        self.__init_node_list_idx = list_idxs[0]
        self.__end_node_list_idx = list_idxs[1]
        
    def GetNodeListIdxs(self):
        return [self.__init_node_list_idx,\
                self.__end_node_list_idx]
        
    def AddModulus(self, E):
        self.E = E
        
    def AddSecondMomentInertia(self, I):
        self.I = I
    
    def AddArea(self, A):
        self.A = A
        
    def AddInitNode(self, init_node):
        self.init_node = init_node
        
    def AddEndNode(self, end_node):
        self.end_node = end_node
        
    def AddElemType(self, elem_type):
        self.elem_type = elem_type
        
    def SetNearAxialLoad(self, force):
        self.near_axial_load = force
        
    def SetFarAxialLoad(self, force):
         self.far_axial_load = force
         
    def SetNearShearLoad(self, force):
        self.near_shear_load = force
        
    def SetFarShearLoad(self, force):
        self.far_shear_load = force

    def SetNearMomentLoad(self, load):
        self.near_moment_load = load
    
    def SetFarMomentLoad(self, load):
        self.far_moment_load = load

    def Print(self):
        print('BarIdx = ', self.idx)
        # print('ListIdx Nodes = ', self.__init_node_list_idx, ', ', self.__end_node_list_idx)
        # print('Modulus = ', self.E)
        # print('Second Moment of Inertia = ', self.I)
        # print('Area = ', self.A)
        if self.elem_type == "truss":
            print('Axial load is ', self.far_axial_load)
        elif self.elem_type == "frame":
            print('Near Axial load is ', self.near_axial_load)
            print('Far Axial load is ', self.far_axial_load)
            print('Shear at near node is ', self.near_shear_load)
            print('Shear at far node is ', self.far_shear_load)
            print('Moment at near node is ', self.near_moment_load)
            print('Moment at far node is ', self.far_moment_load)
        print('')