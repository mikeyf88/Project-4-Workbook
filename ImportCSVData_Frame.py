#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 14 09:12:03 2021

@author: kendrick
"""

import sys
from Classes_Frame import Node
from Classes_Frame import Bar

import SectionMaterialConverter_Frame as SectionMaterialConverter_Frame

def DefineElementType(elem):
    string = elem.strip().lower() # remove spaces and make lower case
    if(string=="truss"):
        return "truss"
    elif(string=="beam"):
        return "beam"
    elif(string=="frame"):
        return "frame"
    else:
        print("Unknown type of element input. Check your CSV input elemet type.")
        return "" #sys.exit()

# A blank (or missing) load cell means no load
def ReadLoad(commaline, idx):
    if(idx >= len(commaline) or commaline[idx].strip() == ""):
        return 0.0
    return float(commaline[idx])

def LoadData(input_geometry, section_file=None, material_file=None):
    nodedata = []
    bardata = []
    node_idx = 0
    bar_idx = 0
    nodeflag = False
    barflag = False
    # ensure that the input file is a CSV file
    if(input_geometry.split('.')[-1] !='csv'):
        print("Input must be a csv file. Please input a csv file with file extension .csv included in the end of the input file name.")
        sys.exit()
    # open the file
    with open(input_geometry, 'r') as f:
        # Iterate through all lines
        for line in f:
            # otherwise, split the line
            splitline = line.split();
            commaline = line.strip().split(',')
            # Skip blank rows (Excel often saves rows such as ",,,,,,,")
            if(commaline[0].strip() == ""):
                continue
            if('nodes' in commaline[0].lower()):
                barflag = False
                nodeflag = True
                continue
            elif('beams' in commaline[0].lower() or 'bars' in commaline[0].lower()):
                barflag = True
                nodeflag = False
                continue
            # Skip headers
            elif('index' in commaline[0].lower()):
                continue
            
            # node is flagged
            if(nodeflag):
                tempnode = Node(node_idx, int(commaline[0]))
                
                tempnode.AddLocation([float(commaline[1]), float(commaline[2])])
                tempnode.AddConstraint(commaline[3].strip())
                tempnode.AddExternalXForce(ReadLoad(commaline, 4))
                tempnode.AddExternalYForce(ReadLoad(commaline, 5))
                tempnode.AddExternalZMoment(ReadLoad(commaline, 6))
                
                node_idx += 1
                nodedata.append(tempnode)
            elif(barflag):
                tempbeam = Bar(bar_idx)
                
                tempbeam.AddNodeListIdxs([int(commaline[1]),int(commaline[2])])
                tempbeam.AddModulus(SectionMaterialConverter_Frame.MaterialToEMod(commaline[4], material_file))
                tempbeam.AddSecondMomentInertia(SectionMaterialConverter_Frame.SectionToMomInertia(commaline[3], section_file))
                tempbeam.AddArea(SectionMaterialConverter_Frame.SectionToArea(commaline[3], section_file))
                tempbeam.AddElemType(DefineElementType(commaline[5]))
                
                bar_idx += 1
                bardata.append(tempbeam)
                    
    # create dictionary between list indices and their nodes
    list_idx_to_node = {}
    
    # print data            
    for node in nodedata:
        list_idx_to_node.update({node.GetNodeListIdx(): node})
    for bar in bardata:        
        bar.AddInitNode(list_idx_to_node[bar.GetNodeListIdxs()[0]])
        bar.AddEndNode(list_idx_to_node[bar.GetNodeListIdxs()[1]])
        
        list_idx_to_node[bar.GetNodeListIdxs()[0]].AppendToBars(bar)
        list_idx_to_node[bar.GetNodeListIdxs()[1]].AppendToBars(bar)
    
    # do not add moment dofs when all bars incident with a node 
    # are truss elements
    for node in nodedata:
        moment_dof = False
        for bar in node.bars:
            if (bar.elem_type != "truss"):
                moment_dof = True
                break
        if (not moment_dof):
            node.SetNoMoment()
    
    return [nodedata, bardata]
