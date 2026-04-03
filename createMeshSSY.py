# -*- coding: utf-8 -*-
"""
Created on Mon Oct 21 11:23:50 2024

@author: cvaninnis
"""

import gmsh
import sys
import math
import os
import fileinput
from scipy.optimize import fsolve
import numpy as np
import time

def equations(p, *data):
    # Solves a 2-equation system to find the geometric progression ratio (x) and
    # number of divisions (y) for a biased mesh segment.
    # Given total length Sn, first element size U1, and last element size Un:
    #   eq1: Sn = U1*(1 - x^y)/(1 - x)  -> geometric series sum
    #   eq2: Un = U1 * x^(y-1)           -> last element size from ratio
    Sn, U1, Un = data
    x, y = p    
    return (Sn-U1*(1-x**y)/(1-x), Un-U1*x**(y-1))

def createParamMeshSSY(cohesivePropInt,cohesivePropC, geoDim, lcoh,jobnummer):
    # Builds a parametric 2D SSY (Small-Scale Yielding) mesh using GMSH.
    # The geometry includes a structured adhesive layer with groove/plateau features,
    # two concentric semi-circular far-field boundaries, and cohesive zone surfaces.
    # The mesh is exported as an Abaqus .inp file.
    #
    # Arguments:
    #   cohesivePropInt : [E, sigma_c, Gc] for the interface cohesive layer
    #   cohesivePropC   : [E, sigma_c, Gc] for the bulk cohesive material
    #   geoDim          : [D, W, S]  -- D=adhesive thickness, W=groove width, S=plateau width
    #   lcoh            : cohesive element size (also used as cohesive strip thickness)
    #   jobnummer       : job index used in the output filename
    
    #read the "PropertiesModel.txt" file
    # Interface cohesive zone properties
    Eint = cohesivePropInt[0]
    sigmacInt = cohesivePropInt[1]
    GcInt = cohesivePropInt[2]
    # Irwin characteristic length of the interface cohesive zone
    ls_interface = Eint*GcInt/(sigmacInt**2)
    
    # Bulk cohesive zone properties
    ECoh = cohesivePropC[0]
    sigmacCoh = cohesivePropC[1]
    GcCoh = cohesivePropC[2]
    # Irwin characteristic length of the bulk cohesive zone
    ls_cohesive = ECoh*GcCoh/(sigmacCoh**2)
    print(ls_cohesive)
    
    # Unpack geometry dimensions
    D = geoDim[0]   # adhesive layer thickness
    W = geoDim[1]   # groove width
    S = geoDim[2]   # plateau (spacing) width
    
    # Inner SSY semi-circle radius -- large enough to contain the process zone
    Radius = 5*1.5*(S+W)
    # Target element size along the inner arc (arc length / 20 divisions)
    largeElem = Radius*math.pi/2 /20
    # Outer SSY semi-circle radius -- represents the infinite far-field boundary
    Radius2 = 1000*max(D,S+W)
    # Target element size along the outer arc
    largeElem_Out = Radius2*math.pi/2 /20
       
    #Step 1: initializing the posito of the main nodes defining the geometry
    #Step 1a: horiznal direction
    # Build the X-coordinate array by appending groove-plateau unit cells.
    # Each unit adds 4 points: cohesive-strip-start, groove-end, cohesive-strip-end, plateau-end
    X1 =-1.5*(S+W)     # left boundary of the near-crack region
    X2 = 0              # crack-tip / symmetry axis
    X = [X1,X2]
    Xlast = X2
    numbFeatures = 0    # counter for complete groove-plateau units added
    NoGroove = 0        # flag: set to 1 if the domain closes without a full groove
    maxNum = 24         # max number of groove features before forcing domain closure
    maxPoint = 1.5*(S+W)    # right boundary (mirrors X1 by symmetry)
    while Xlast < maxPoint:
        Xnew1 = X[-1] + lcoh       # left edge of groove (thin cohesive strip)
        Xnew2 = Xnew1 + W - lcoh  # right edge of groove body
        Xnew3 = Xnew1 + W         # right edge of groove (= Xnew2 + lcoh)
        Xnew4 = Xnew3 + S         # right edge of plateau
        if Xnew4 > maxPoint:
            # Next feature would exceed domain -- close without adding a full groove
            X=np.append(X,[maxPoint])
            Xlast = maxPoint+1
            NoGroove = 1
        else:
            X = np.append(X,[Xnew1,Xnew2,Xnew3,Xnew4])
            numbFeatures = numbFeatures + 1
            if Xnew4 == maxPoint:
                # Groove lands exactly on the boundary -- clean closure
                Xlast = maxPoint+1
                NoGroove = 0
            elif numbFeatures == maxNum:
                if X[-1] < 5:
                    # Domain is still small -- allow more features
                    maxNum = maxNum + 2
                else:
                    # Force closure by appending the right boundary point
                    X=np.append(X,[maxPoint])
                    Xlast = maxPoint+1 
                    NoGroove = 1      
    print(str(numbFeatures) + " grooves have been created")
    #Step 1b: vertical direction
    # Define the 6 Y-levels forming the adhesive layer and surrounding adherends:
    #   Y1 -- bottom of domain
    #   Y2 -- bottom face of adhesive layer (-D)
    #   Y3 -- top of bottom cohesive strip (Y2 + lcoh)
    #   Y4 -- crack plane / mid-plane (y = 0)
    #   Y5 -- bottom of top cohesive strip (Y4 + lcoh)
    #   Y6 -- top of domain
    Y4 = 0
    Y1 = -max(0.5*(S+W),1.5*D)
    Y2 = - D
    Y3 = Y2 + lcoh
    Y5 = Y4 + lcoh
    Y6 = Y5 + max(0.5*(S+W),1.5*D)
    Y = [Y1,Y2,Y3,Y4,Y5,Y6]
    
    
    gmsh.initialize()
    gmsh.option.setNumber("General.Verbosity",0)    # suppress GMSH console output
    gmsh.model.add("AnewModel")
    gmsh.model.mesh.createGeometry()
    
    #Step 2: create the principal nodes of the geometry
    # Grid nodes numbered as: nodeNumber = row_index*100 + col_index+1
    for i in range(len(Y)):
        for j in range(len(X)):
            nodeNumber = i*100 + j+1
            gmsh.model.geo.addPoint(X[j], Y[i], 0, 1, nodeNumber)
    
    # Nodes on the inner SSY semi-circle boundary (IDs 601-606)
    gmsh.model.geo.addPoint(0, -Radius, 0, 1, 601)       # bottom of inner circle
    gmsh.model.geo.addPoint(-Radius, 0, 0, 1, 602)       # left of inner circle at y=0
    gmsh.model.geo.addPoint(-Radius, lcoh, 0, 1, 603)    # left of inner circle at y=lcoh
    gmsh.model.geo.addPoint(0,Radius+lcoh, 0, 1, 604)    # top of inner circle
    gmsh.model.geo.addPoint(Radius, lcoh, 0, 1, 605)     # right of inner circle at y=lcoh
    gmsh.model.geo.addPoint(Radius, 0, 0, 1, 606)        # right of inner circle at y=0
    # Nodes on the outer SSY semi-circle boundary (IDs 701-706)
    gmsh.model.geo.addPoint(0, -Radius2, 0, 1, 701)      # bottom of outer circle
    gmsh.model.geo.addPoint(-Radius2, 0, 0, 1, 702)      # left of outer circle at y=0
    gmsh.model.geo.addPoint(-Radius2, lcoh, 0, 1, 703)   # left of outer circle at y=lcoh
    gmsh.model.geo.addPoint(0,Radius2+lcoh, 0, 1, 704)   # top of outer circle
    gmsh.model.geo.addPoint(Radius2, lcoh, 0, 1, 705)    # right of outer circle at y=lcoh
    gmsh.model.geo.addPoint(Radius2, 0, 0, 1, 706)       # right of outer circle at y=0
    
    #Step 3: create the contours
    #3.1 create the horizontal lines
    # Line numbering mirrors node numbering: curveNumber = row_index*100 + col_index+1
    noLine = 0
    for i in range(len(Y)):
        for j in range(len(X)-1):
            nodeNumber = i*100 + j+1
            curveNumber = i*100 + j+1
            gmsh.model.geo.addLine(nodeNumber, nodeNumber+1, curveNumber)
    
    # Radial connector lines between the structured grid edges and the inner circle
    gmsh.model.geo.addLine(602, 301, 701)           # left side, lower half (y=0 row to grid)
    gmsh.model.geo.addLine(603, 401, 801)           # left side, upper half (y=lcoh row to grid)
    gmsh.model.geo.addLine(400+len(X),605 , 802)    # right side, upper half (grid to inner circle)
    gmsh.model.geo.addLine(300+len(X),606, 702)     # right side, lower half (grid to inner circle)
    # Radial connector lines between inner and outer circles
    gmsh.model.geo.addLine(702,602, 700)            # left side lower (outer to inner)
    gmsh.model.geo.addLine(703,603,800)             # left side upper (outer to inner)
    gmsh.model.geo.addLine(605, 705 , 803)          # right side upper (inner to outer)
    gmsh.model.geo.addLine(606,706, 703)            # right side lower (inner to outer)
    
    
    #3.2 create the vertical lines
    # Line numbering: curveNumber = (col_index+1)*1000 + row_index*100
    # curveNumber 1300 is intentionally skipped -- it corresponds to the initial crack mouth
    for i in range(len(X)):
        for j in range(len(Y)-1):
            nodeNumber = j*100 + i+1
            curveNumber = (i+1)*1000 + j*100
            if curveNumber == 1300:
                noLine = 0  # skip -- no vertical line at the crack tip location
            else:
                gmsh.model.geo.addLine(nodeNumber, nodeNumber+100, curveNumber)

    # Vertical connectors between the structured grid and the inner circle (crack-tip column)
    gmsh.model.geo.addLine(601, 2, (len(Y)+1)*1000+1)                   # bottom: inner circle to grid
    gmsh.model.geo.addLine((len(Y)-1)*100+2, 604, (len(Y)+1)*1000+2)   # top: grid to inner circle
    gmsh.model.geo.addLine(606,605, 1390)                                # short bridge between y=0 and y=lcoh on right inner circle
    # Vertical connectors between inner and outer circles
    gmsh.model.geo.addLine(701,601, (len(Y)+3)*1000+1)   # bottom: outer to inner circle
    gmsh.model.geo.addLine(604, 704, (len(Y)+3)*1000+2)  # top: inner to outer circle
    gmsh.model.geo.addLine(706,705, 1391)                 # short bridge on right outer circle
    
    #create circle for SSY model
    # Inner circle arcs -- centre of lower half at node 302, upper half at node 402
    gmsh.model.geo.addCircleArc(602,302,601, (len(Y)+2)*1000 +1)   # lower-left arc
    gmsh.model.geo.addCircleArc(601,302,606, (len(Y)+2)*1000 +2)   # lower-right arc
    gmsh.model.geo.addCircleArc(605,402,604, (len(Y)+2)*1000 +3)   # upper-right arc
    gmsh.model.geo.addCircleArc(604,402,603, (len(Y)+2)*1000 +4)   # upper-left arc
    # Outer circle arcs -- same centre nodes as inner circle
    gmsh.model.geo.addCircleArc(702,302,701, (len(Y)+4)*1000 +1)   # lower-left arc
    gmsh.model.geo.addCircleArc(701,302,706, (len(Y)+4)*1000 +2)   # lower-right arc
    gmsh.model.geo.addCircleArc(705,402,704, (len(Y)+4)*1000 +3)   # upper-right arc
    gmsh.model.geo.addCircleArc(704,402,703, (len(Y)+4)*1000 +4)   # upper-left arc
    
    gmsh.model.geo.synchronize()
    
   #Step 4: create the surfaces
    noSurf = 0
    SurfacesList = []       # structured surfaces that will receive transfinite meshing
    surfaceNotStruc = []    # unstructured surfaces (free meshing)
    # Loop over every grid cell; surface numbering: row_index*1000 + col_index+1
    for i in range(len(Y)-1):
        for j in range(len(X)-1):
            surfNumber = i*1000 + j+1
            if j == 0 and i == 3: #create the initial crack -- skip lower-left cell at crack row
                noSurf = 0;
            elif j == 1 and i == 3: #create the initial crack -- skip lower-right cell at crack row
                noSurf = 0;            
            else:
                # Define the four bounding curves of the cell (CCW loop)
                lineBottom = i*100 + j+1
                lineRight = (j+2)*1000 + i*100
                lineTop = (i+1)*100 + j+1
                lineLeft =  (j+1)*1000 + i*100  
                gmsh.model.geo.addCurveLoop([lineBottom, lineRight, -(lineTop), -(lineLeft)], surfNumber) 
                gmsh.model.geo.addPlaneSurface([surfNumber],surfNumber)
                SurfacesList = np.append(SurfacesList,surfNumber)
    
    # Inner semi-circle sector surfaces (10001-10005)
    # Bottom-left sector: connects the left grid edge to the lower-left arc
    gmsh.model.geo.addCurveLoop([8001,7001,-1,1000,1100,1200,-701], 10001) 
    gmsh.model.geo.addPlaneSurface([10001],10001)
    # Collect interior grid boundary edges for the bottom and top arc sector loops
    surfaceBottomCircle = []
    surfaceTopCircle = []
    for j in range(len(X)-1):
        if j>0:
            # Bottom boundary edges traversed right-to-left (negated)
            curveNumber = j+1
            surfaceBottomCircle= np.append(-curveNumber,surfaceBottomCircle)
            # Top boundary edges traversed left-to-right
            curveNumber = (len(Y)-1)*100+j+1
            surfaceTopCircle.append(curveNumber)
            # Iterate over all vertical column lines (loop kept for structural consistency)
            for i in range(len(X)):
                for j in range(len(Y)-1):
                    nodeNumber = j*100 + i+1
                    curveNumber = (i+1)*1000 + j*100
    index = int(len(X))
    # Bottom-right sector: closes the lower arc loop with the right grid edge
    surfaceBottomCircle = np.append([-7001,8002,-702,-(index*1000+200),-(index*1000+100), -(index*1000)],surfaceBottomCircle)
    gmsh.model.geo.addCurveLoop(surfaceBottomCircle, 10002) 
    gmsh.model.geo.addPlaneSurface([10002],10002)
    
    # Right-side bridge sector: thin strip connecting the two inner arc quadrants at y=0/lcoh
    gmsh.model.geo.addCurveLoop([702,1390, -802,-int(len(X)*1000+300)],10003) 
    gmsh.model.geo.addPlaneSurface([10003],10003)
    
    # Top-right sector: closes the upper arc loop with the right grid edge
    surfaceTopCircle=np.append(surfaceTopCircle,[-int(len(X)*1000+400),802,8003,-7002])
    gmsh.model.geo.addCurveLoop(surfaceTopCircle, 10004) 
    gmsh.model.geo.addPlaneSurface([10004],10004)
    
    # Top-left sector: connects the left grid edge to the upper-left arc
    gmsh.model.geo.addCurveLoop([801,1400,501,7002,8004], 10005) 
    gmsh.model.geo.addPlaneSurface([10005],10005)
    
    # Annular sector surfaces between inner and outer circles (11001-11005)
    gmsh.model.geo.addCurveLoop([10001,9001,-8001,-700], 11001)     # lower-left annular sector
    gmsh.model.geo.addPlaneSurface([11001],11001)
    
    gmsh.model.geo.addCurveLoop([10002,-703,-8002,-9001],11002)     # lower-right annular sector
    gmsh.model.geo.addPlaneSurface([11002],11002)
    
    gmsh.model.geo.addCurveLoop([703,1391,-803,-1390],11003)        # right-side annular bridge (cohesive strip)
    gmsh.model.geo.addPlaneSurface([11003],11003)
    
    gmsh.model.geo.addCurveLoop([803,10003,-9002,-8003], 11004)     # upper-right annular sector
    gmsh.model.geo.addPlaneSurface([11004],11004)
    
    gmsh.model.geo.addCurveLoop([-8004,9002,10004,800], 11005)      # upper-left annular sector
    gmsh.model.geo.addPlaneSurface([11005],11005)
                    
    gmsh.model.geo.synchronize()
    
    #Step 5: Meshing
    #create the vertical node distribution
    # Target element size in the cohesive layer (fraction of interface characteristic length)
    lcohesive_ver = ls_interface/5
    lcohesive_ver = min(lcohesive_ver,D/5)     # also limit to a fraction of adhesive thickness
    
    # Target element size in the horizontal cohesive direction
    lcohesive_hor = ls_cohesive/5
    lcohesive_hor = min(lcohesive_hor,S/5,W/5)
    
    # Enforce a maximum aspect ratio of 3 between horizontal and vertical cohesive sizes
    if lcohesive_hor>3*lcohesive_ver:
        lcohesive_hor=3*lcohesive_ver
    elif 3*lcohesive_hor<lcohesive_ver:
        lcohesive_ver=3*lcohesive_hor
            
    
    if lcohesive_ver < 0.002:
        runSimu = 1     # flag extremely small elements -- caller may use this to skip simulation
      
    # distance of the segments
    # Compute heights of each Y-band
    distanceY = []
    for z in range(len(Y)-1):
            distanceY.append(Y[z+1] - Y[z]) 
  
    # Assign transfinite seeding to every vertical line in the structured grid
    for i in range(len(X)):
        for j in range(len(Y)-1):
            lineNumber = (i+1)*1000 + j*100
            if lineNumber == 1300: #there is no line with this number
                LinePresent = 0
            else: # there exists a line with this number
                LinePresent = 1            
            if LinePresent ==1:
                if j == 0 or j == 4:
                    # Outer adherend rows: graded distribution, elements coarsen away from adhesive
                    minSize = max(lcohesive_ver,0.05)
                    maxSize = min(20*lcohesive_ver,D/3)
                    maxSize = max(maxSize,minSize)
                    minSize_vert = maxSize  # store for later use in circle-connector seeding
                    spreadData =  (distanceY[j],minSize,maxSize)
                    n0 = ((distanceY[j]/maxSize)+(distanceY[j]/minSize))/2         
                    r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
                    n = round(n) + 1
                    r = round(r,4)  
                    if j == 4 :
                        r = round(1/r,4)    # flip progression for top segment (fine at top)
                    gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = 1/r)
                elif j == 1 or j == 3: # horizontal cohesive element row
                    # Cohesive interface strip -- single element thickness (2 nodes only)
                    gmsh.model.mesh.setTransfiniteCurve(lineNumber, 2, meshType = "Progression", coef = 1)
                else: #vertical cohesive element rows
                    # Interior of adhesive layer -- uniform distribution
                    n = distanceY[j]/lcohesive_ver
                    n = round(n) + 1
                    gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = 1)
    
    # Seed the vertical connector lines from the structured grid to the inner circle
    # Graded from adherend size (minSize_vert) up to the arc element size (maxSize_vert)
    maxSize_vert = largeElem*2
    distanceVert= Radius+lcoh-Y6    
    spreadData =  (distanceVert,minSize_vert,maxSize_vert)
    n0 = ((distanceVert/maxSize_vert)+(distanceVert/minSize_vert))/2         
    r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
    n = round(n) + 1
    r = round(r,4)
    gmsh.model.mesh.setTransfiniteCurve(7002, n, meshType = "Progression", coef = r)           # top connector
    gmsh.model.mesh.setTransfiniteCurve(7001, n, meshType = "Progression", coef = round(1/r,4))  # bottom connector (flipped)
    
    # Seed the vertical connectors between inner and outer circles
    # Graded from the inner arc size (minSize_vert) up to the outer arc size (maxSize_vert)
    minSize_vert = largeElem
    maxSize_vert = largeElem_Out
    distanceVert= Radius2-Radius    
    spreadData =  (distanceVert,minSize_vert,maxSize_vert)
    n0 = ((distanceVert/maxSize_vert)+(distanceVert/minSize_vert))/2         
    r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
    n = round(n) + 1
    r = round(r,4)
    gmsh.model.mesh.setTransfiniteCurve(9002, n, meshType = "Progression", coef = r)           # right connector
    gmsh.model.mesh.setTransfiniteCurve(9001, n, meshType = "Progression", coef = round(1/r,4))  # left connector (flipped)

    #create the horizontal node distribution
    # Compute widths of each X-band
    distanceX = []
    for z in range(len(X)-1):
            distanceX.append(X[z+1] - X[z])
        
    # horizontal node distriubtion   
    # Assign transfinite seeding to every horizontal line in the structured grid
    for i in range(len(Y)):
        for j in range(len(X)-1):
            lineNumber = i*100 + j+1
            if j == 0: # mesh before the crack -- graded from left boundary toward first groove
                minSize = min(lcohesive_hor,W/5)
                maxSize = max(minSize,0.5)  
                maxSize_begin = maxSize     # store for later use in circle-connector seeding
                spreadData =  (distanceX[j],minSize,maxSize)
                n0 = ((distanceX[j]/maxSize)+(distanceX[j]/minSize))/2         
                r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
                n = round(n) + 1
                r = round(1/r,4)            # flip: fine elements near the first groove
                gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = r)                
            elif j+1 >1 +4*numbFeatures:
                # Last segment: graded from last groove to the right boundary
                minSize = min(lcohesive_hor,S/5)
                maxSize = max(minSize*5,0.5)    
                maxSize_end = maxSize       # store for later use in circle-connector seeding
                spreadData =  (distanceX[j],minSize,maxSize)
                n0 = ((distanceX[j]/maxSize)+(distanceX[j]/minSize))/2         
                r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
                n = round(n) + 1
                r = round(r,4)                                          
                gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = r) 
            elif j%2 != 0: #distribution when we have the vertical cohesive elements
                # Thin cohesive interface strip -- single element (2 nodes)
                gmsh.model.mesh.setTransfiniteCurve(lineNumber, 2, meshType = "Progression", coef = 1)
            else: #when we have the horizontal cohesive elements
                # Interior groove or plateau -- uniform distribution
                if j%4 == 0:
                    sizeElem = min(lcohesive_hor,S/5)   # plateau segment
                else:
                    sizeElem = min(lcohesive_hor,W/5)   # groove segment
                n = distanceX[j]/sizeElem
                n = round(n) + 1
                gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = 1)
    
    # Seed horizontal connectors from the structured grid to the inner circle
    # Left side: graded from the grid edge size (maxSize_begin) up to the arc element size
    maxSize_vert = largeElem*2
    distanceVert= Radius-maxPoint    
    spreadData =  (distanceVert,maxSize_begin,maxSize_vert)
    n0 = ((distanceVert/maxSize_vert)+(distanceVert/maxSize_begin))/2         
    r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
    n = round(n) + 1
    r = round(1/r,4)
    gmsh.model.mesh.setTransfiniteCurve(701, n, meshType = "Progression", coef = r)    # left-bottom connector
    gmsh.model.mesh.setTransfiniteCurve(801, n, meshType = "Progression", coef = r)    # left-top connector
    #maxSize_end=0.5
    # Right side: graded from the grid edge size (maxSize_end) up to the arc element size
    spreadData =  (distanceVert,maxSize_end,maxSize_vert)
    n0 = ((distanceVert/maxSize_vert)+(distanceVert/maxSize_end))/2         
    r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
    n = round(n) + 1
    r = round(r,4)
    gmsh.model.mesh.setTransfiniteCurve(702, n, meshType = "Progression", coef = r)    # right-bottom connector
    gmsh.model.mesh.setTransfiniteCurve(802, n, meshType = "Progression", coef = r)    # right-top connector
    
    # Seed horizontal connectors between inner and outer circles
    # Graded from the inner arc size (minSize_vert) up to the outer arc size (maxSize_vert)
    minSize_vert = largeElem
    maxSize_vert = largeElem_Out
    distanceVert= Radius2-Radius    
    spreadData =  (distanceVert,minSize_vert,maxSize_vert)
    n0 = ((distanceVert/maxSize_vert)+(distanceVert/minSize_vert))/2         
    r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
    n = round(n) + 1
    r = round(1/r,4)
    gmsh.model.mesh.setTransfiniteCurve(800, n, meshType = "Progression", coef = r)              # left-top
    gmsh.model.mesh.setTransfiniteCurve(700, n, meshType = "Progression", coef = r)              # left-bottom
    gmsh.model.mesh.setTransfiniteCurve(803, n, meshType = "Progression", coef = round(1/r,4))   # right-top (flipped)
    gmsh.model.mesh.setTransfiniteCurve(703, n, meshType = "Progression", coef = round(1/r,4))   # right-bottom (flipped)
    
    #mesh the circle arcs
    # Uniform seeding on all inner and outer arc curves
    sizeElem = largeElem
    lengthArc = Radius*math.pi/2
    n = int(lengthArc/sizeElem)+1 
    gmsh.model.mesh.setTransfiniteCurve(8001, n, meshType = "Progression", coef = 1)   # inner lower-left arc
    gmsh.model.mesh.setTransfiniteCurve(8002, n, meshType = "Progression", coef = 1)   # inner lower-right arc
    gmsh.model.mesh.setTransfiniteCurve(8003, n, meshType = "Progression", coef = 1)   # inner upper-right arc
    gmsh.model.mesh.setTransfiniteCurve(8004, n, meshType = "Progression", coef = 1)   # inner upper-left arc
    gmsh.model.mesh.setTransfiniteCurve(10001, n, meshType = "Progression", coef = 1)  # outer lower-left arc
    gmsh.model.mesh.setTransfiniteCurve(10002, n, meshType = "Progression", coef = 1)  # outer lower-right arc
    gmsh.model.mesh.setTransfiniteCurve(10003, n, meshType = "Progression", coef = 1)  # outer upper-right arc
    gmsh.model.mesh.setTransfiniteCurve(10004, n, meshType = "Progression", coef = 1)  # outer upper-left arc
     #generatue the mesh 
    # Apply transfinite surface constraints and build the list of quad-exploitable surfaces
    allExploit = []
    notinExploit = 0
    for i in range(len(SurfacesList)):
        surfNumber = int(SurfacesList[i])
        gmsh.model.mesh.setTransfiniteSurface(surfNumber, arrangement = "Right")
        # Y-band 1 (surface IDs 1000-1999): skip vertical cohesive surfaces (odd residue in groove range)
        if surfNumber-1000>0 and surfNumber-1000<1000:
            residue = surfNumber-1000
            if residue>1 and residue%2!=0 and residue<(3+4*numbFeatures):
                noinExploit = 0     # vertical cohesive surface -- exclude from recombination
            else:
                allExploit = np.append(allExploit,SurfacesList[i])
        # Y-band 3 (surface IDs 3000-3999): same logic
        elif surfNumber-3000>0 and surfNumber-3000<1000:
            residue = surfNumber-3000
            if residue>1 and residue%2!=0 and residue<(3+4*numbFeatures):
                notinExploit = 0    # vertical cohesive surface -- exclude from recombination
            else:
                allExploit = np.append(allExploit,SurfacesList[i])
        else:
            allExploit = np.append(allExploit,SurfacesList[i])
            
    # Apply transfinite constraints to the annular sector surfaces
    gmsh.model.mesh.setTransfiniteSurface(11001, arrangement = "Right")
    gmsh.model.mesh.setTransfiniteSurface(11002, arrangement = "Right")
    gmsh.model.mesh.setTransfiniteSurface(11004, arrangement = "Right")
    gmsh.model.mesh.setTransfiniteSurface(11005, arrangement = "Right")
    # Combine all surface lists: structured exploitable + unstructured + circle sectors
    allSurfaces = np.append(allExploit,surfaceNotStruc)
    allSurfaces=np.append(allSurfaces,[10001,10002,10003,10004,10005,11001,11002,11003,11004,11005])
    
    ##create the different sets
    #containing all the surfaces, nodes, elements that must be used
    gr1 = gmsh.model.addPhysicalGroup(2, allSurfaces, 10001)
    gmsh.model.setPhysicalName(10001, gr1, "ALL")
    
    #contain all the cohesive elements
    # Build surface ID lists for each cohesive zone physical group
    edgesList = []      # vertical cohesive strips at groove edges
    grooveList = []     # groove base (horizontal cohesive) surfaces
    plateauList = []    # plateau (horizontal cohesive) surfaces
    for i in range(numbFeatures):
        edgesList = np.append(edgesList,[2002+4*i,2004+4*i])   # two edge strips per groove
        grooveList = np.append(grooveList,1003+4*i)             # one groove surface per feature
        plateauList = np.append(plateauList,3001+4*(i+1))       # one plateau surface per feature
    if NoGroove == 1:
        # Add the closing plateau that has no matching groove
        plateauList = np.append(plateauList,3001+4*numbFeatures+1)
    np.append(plateauList,11003)   # include the right-side annular cohesive strip
    cohesiveElements = np.append(plateauList,grooveList)
    cohesiveElements = np.append(cohesiveElements,10003)    # include the inner-circle bridge strip
    gr2 = gmsh.model.addPhysicalGroup(2, cohesiveElements, 10002)
    gmsh.model.setPhysicalName(10002, gr2, "COHESIVEHOR")   # horizontal cohesive elements
    
    gr5 = gmsh.model.addPhysicalGroup(2, edgesList, 10005)
    gmsh.model.setPhysicalName(10005, gr5, "COHESIVEVER")   # vertical cohesive elements (groove edges)
    
    # Additional vertical cohesive sub-groups for post-processing
    gr10 = gmsh.model.addPhysicalGroup(2, [11003], 10010)
    gmsh.model.setPhysicalName(10010, gr10, "COHESIVEVER2")     # circle bridge cohesive strip
    
    gr11 = gmsh.model.addPhysicalGroup(2, [1003], 10011)
    gmsh.model.setPhysicalName(10011, gr11, "COHESIVEVER3")     # first groove cohesive surface
    
    #bottom adherend
    # Collect all surfaces belonging to the bottom adherend (below the adhesive layer)
    bottomadherend = []
    topadherend = []
    for i in range(len(X)-1):
        bottomadherend = np.append(bottomadherend,i+1)         # bottom grid row
        topadherend = np.append(topadherend,4000+i+1)          # top grid row
    for i in range(len(plateauList)):
        # Add the two adherend rows directly below each plateau cohesive surface
        bottomadherend = np.append(bottomadherend,[plateauList[i]-2000,plateauList[i]-1000])
    
    # Add the inner and outer left-side circle sectors to the bottom adherend
    bottomadherend = np.append(bottomadherend,[1001,2001,10001,10002,11001,11002])
    gr3 = gmsh.model.addPhysicalGroup(2, bottomadherend, 10003)
    gmsh.model.setPhysicalName(10003, gr3, "BOTTOMADHEREND")
    
    #top adherend
    # Collect all surfaces belonging to the top adherend (above the adhesive layer)
    interlayer = []
    polymer=[]
    for i in range(len(edgesList)):
        # Add the surfaces two Y-bands above each vertical cohesive edge strip
        topadherend = np.append(topadherend,edgesList[i]+2000)
    for i in range(len(grooveList)):
        # Add the surfaces one and three Y-bands above each groove surface
        topadherend = np.append(topadherend,[grooveList[i]+1000,grooveList[i]+3000])
        # The middle Y-band above each groove belongs to the polymer (filler) group
        polymer = np.append(polymer,[grooveList[i]+2000])
    for i in range(len(plateauList)):
        # Add the surface one Y-band above each plateau cohesive surface
        topadherend = np.append(topadherend,plateauList[i]+1000)
    # Add the right-side and upper circle sectors to the top adherend
    topadherend = np.append(topadherend,[5001,10004,10005,11004,11005])
    gr4 = gmsh.model.addPhysicalGroup(2, topadherend, 10004)
    gmsh.model.setPhysicalName(10004, gr4, "TOPADHEREND") 
    
    # Polymer (groove filler) surfaces
    gr6 = gmsh.model.addPhysicalGroup(2, polymer, 10006)
    gmsh.model.setPhysicalName(10006, gr6, "POLYMER")
    # Bottom and top circle arc boundary lines (for applying SSY boundary conditions)
    gr8 = gmsh.model.addPhysicalGroup(1, [10001,10002], 10008)
    gmsh.model.setPhysicalName(10008, gr8, "BOTTOMCIRCLE")
    gr9 = gmsh.model.addPhysicalGroup(1, [10003,10004], 10009)
    gmsh.model.setPhysicalName(10009, gr9, "TOPCIRCLE") 
    
    #generate the model
    gmsh.option.setNumber("Mesh.Algorithm", 1)  # use Delaunay algorithm
    gmsh.model.mesh.generate(2)                 # generate 2D mesh
    gmsh.model.mesh.recombine()                 # recombine triangles into quads where possible
    gmsh.model.geo.AutoCoherence= 0    
    gmsh.model.geo.synchronize()  

    # Write the mesh to an Abaqus input file
    nameFile = "actualINPUT"+ str(jobnummer) + ".inp"
    gmsh.write(nameFile)
    print(nameFile)
   
    # if '-nopopup' not in sys.argv:
    #            gmsh.fltk.run()
        
    gmsh.finalize()
