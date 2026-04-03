# -*- coding: utf-8 -*-
"""
Created on Mon Oct 21 11:23:50 2024

@author: cvaninnis
"""

import gmsh
import sys
from scipy.optimize import fsolve
import numpy as np

def equations(p, *data):
    # Solves a 2-equation system to find the geometric progression ratio (x) and
    # number of divisions (y) for a biased mesh segment.
    # Given total length Sn, first element size U1, and last element size Un:
    #   eq1: Sn = U1*(1 - x^y)/(1 - x)  -> geometric series sum
    #   eq2: Un = U1 * x^(y-1)           -> last element size from ratio
    Sn, U1, Un = data
    x, y = p
    return (Sn-U1*(1-x**y)/(1-x), Un-U1*x**(y-1))

def createParamMeshDCB(BotAdherend, TopAdherend, cohesive_int,cohesive_coh, geoDim,polymer, lcoh,jobnummer):
    # Builds a parametric 2D mesh for a DCB (Double Cantilever Beam) fracture model using GMSH.
    # The geometry consists of two adherends bonded through an adhesive layer with
    # groove/plateau surface features and cohesive zone interfaces.
    # The mesh is exported as an Abaqus .inp file.
    #
    # Arguments:
    #   BotAdherend  : [E, h] -- Young's modulus and thickness of the bottom adherend
    #   TopAdherend  : [E, h] -- Young's modulus and thickness of the top adherend
    #   cohesive_int : [sigma_c, Gc] -- strength and fracture energy of the interface cohesive zone
    #   cohesive_coh : [sigma_c, Gc] -- strength and fracture energy of the bulk cohesive material
    #   geoDim       : [D, W, S] -- groove depth, groove width, plateau (spacing) width
    #   polymer      : [E, h] -- Young's modulus and thickness of the polymer interlayer
    #   lcoh         : cohesive element size (also used as cohesive strip thickness)
    #   jobnummer    : job index used in the output filename

    # Unpack adherend and material properties
    E1 = BotAdherend[0]
    h1 = BotAdherend[1]    
    E2 = TopAdherend[0]
    h2 = TopAdherend[1]
    sigmac_i = cohesive_int[0]
    Gc_i = cohesive_int[1]
    sigmac_c = cohesive_coh[0]
    Gc_c = cohesive_coh[1]
    
    # Unpack geometry dimensions
    D = geoDim[0]   # groove depth
    W = geoDim[1]   # groove width
    S = geoDim[2]   # plateau (spacing) width
    hp = polymer[1] # polymer interlayer thickness
    Ep = polymer[0] # polymer interlayer Young's modulus
    
    # Irwin characteristic lengths for the interface and bulk cohesive zones
    ls_interface = min(E1,Ep)*Gc_i/sigmac_i**2
    ls_cohesive = Ep*Gc_c/sigmac_c**2
    
    # Target vertical element size in the cohesive layer
    lcohesive_ver = ls_interface/5
    lcohesive_ver = min(lcohesive_ver,D/5)    # also limit to a fraction of the groove depth
    if lcohesive_ver < 0.002:
        runSimu = 1     # flag extremely small elements -- caller may use this to skip simulation
    
    # Target horizontal element size in the cohesive zone
    lcohesive_hor = ls_cohesive/5
    checkDist = min(lcohesive_hor,S/5,W/5)
    if checkDist<0.005:
        lcohesive_hor = ls_cohesive/7   # coarsen slightly to avoid degenerate elements
    
    # Enforce a maximum aspect ratio of 3 between horizontal and vertical cohesive sizes
    if lcohesive_hor>3*lcohesive_ver:
        lcohesive_hor=3*lcohesive_ver
    if 3*lcohesive_hor<lcohesive_ver:
        lcohesive_ver=3*lcohesive_hor

    # Safety check: groove depth must not exceed either adherend thickness
    if D >= h1 or D>= h2:
        print('Error: The depth is larger than adherend thickness')
        sys.exit()
    
    #create the position of the nodes
    # Build the X-coordinate array.
    # X starts with a pre-crack region [0, 54] then a 1mm transition to 55,
    # after which groove-plateau unit cells are appended up to x=100.
    X1 = 0
    X2 = 54    # end of pre-crack region
    X3 = 55    # start of patterned zone (1mm transition)
    X = [X1,X2,X3]
    Xlast = X3
    numbFeatures = 0    # counter for complete groove-plateau units added
    NoGroove = 0        # flag: set to 1 if the domain closes without a full groove
    maxNum = 24         # max number of groove features before forcing domain closure
    while Xlast < 100:
        Xnew1 = X[-1] + lcoh       # left edge of groove (thin cohesive strip)
        Xnew2 = Xnew1 + W - lcoh  # right edge of groove body
        Xnew3 = Xnew1 + W         # right edge of groove (= Xnew2 + lcoh)
        Xnew4 = Xnew3 + S         # right edge of plateau
        if Xnew4 > 100:
            # Next feature would exceed domain -- close without adding a full groove
            X=np.append(X,[100])
            Xlast = 101
            NoGroove = 1
        else:
            X = np.append(X,[Xnew1,Xnew2,Xnew3,Xnew4])
            numbFeatures = numbFeatures + 1
            if Xnew4 == 100:
                # Groove lands exactly on the boundary -- clean closure
                Xlast = 101
                NoGroove = 0
            elif numbFeatures == maxNum:
                if X[-1]-55 < 5:
                    # Patterned zone is still short -- allow more features
                    maxNum = maxNum + 2
                else:
                    # Force closure by appending the right boundary point
                    X=np.append(X,[100])
                    Xlast = 101 
                    NoGroove = 1
            
    print(str(numbFeatures) + " grooves have been created")
    
    # Define the 7 Y-levels for the DCB cross-section:
    #   Y1 -- bottom of domain (y=0)
    #   Y2 -- bottom face of adhesive layer (h1 - D)
    #   Y3 -- top of bottom cohesive strip (Y2 + lcoh)
    #   Y4 -- top face of bottom adherend / bottom face of adhesive (h1)
    #   Y5 -- bottom of top cohesive strip (Y4 + lcoh)
    #   Y6 -- top of polymer interlayer (Y5 + hp)
    #   Y7 -- top of domain (Y6 + h2)
    Y1 = 0
    Y2 = h1 - D
    Y3 = Y2 + lcoh
    Y4 = h1
    Y5 = Y4 + lcoh
    Y6 = Y5 + hp
    Y7 = Y6 + h2
    Y = [Y1,Y2,Y3,Y4,Y5,Y6,Y7]
    
    #create the nodes
    gmsh.initialize()
    gmsh.option.setNumber("General.Verbosity",0)    # suppress GMSH console output
    gmsh.model.add("AnewModel")
    gmsh.model.mesh.createGeometry()
    
    # Grid nodes numbered as: nodeNumber = row_index*100 + col_index+1
    for i in range(len(Y)):
        for j in range(len(X)):
            nodeNumber = i*100 + j+1
            gmsh.model.geo.addPoint(X[j], Y[i], 0, 1, nodeNumber)
    
    #create the horizontal lines
    # Line numbering mirrors node numbering: curveNumber = row_index*100 + col_index+1
    noLine = 0
    for i in range(len(Y)):
        for j in range(len(X)-1):
            nodeNumber = i*100 + j+1
            curveNumber = i*100 + j+1
            gmsh.model.geo.addLine(nodeNumber, nodeNumber+1, curveNumber)
    
    #create the vertical lines
    # Line numbering: curveNumber = (col_index+1)*1000 + row_index*100
    # curveNumber 1300 is intentionally skipped -- corresponds to the initial crack mouth
    for i in range(len(X)):
        for j in range(len(Y)-1):
            nodeNumber = j*100 + i+1
            curveNumber = (i+1)*1000 + j*100
            if curveNumber == 1300:
                noLine = 0  # skip -- no vertical line at the crack tip location
            else:
                gmsh.model.geo.addLine(nodeNumber, nodeNumber+100, curveNumber)
    
    # Collect the right-edge vertical curve IDs (used later for the ENDBEAM boundary node set)
    rightEdge = []
    for i in range(len(Y)-1):
        for j in range(len(X)):
            curveNumber = (j+1)*1000 + i*100
        rightEdge = np.append(rightEdge, curveNumber)         
    
    gmsh.model.geo.synchronize()
    
   # create the surfaces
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
                    
    gmsh.model.geo.synchronize()
    
    #create the vertical node distribution
    # Use the minimum modulus for any size checks (conservative)
    E = min(E1,E2)
    E = min(E,Ep)
    
    runSimu = 0
    # # print(lss)
    
    lCohesive = lcohesive_ver   # active vertical cohesive element size
     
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
                if j == 0 or j == 5:
                    # Outer adherend rows: graded distribution, elements coarsen away from adhesive
                    minSize = max(lCohesive,0.1)
                    maxSize = min(50*lCohesive,0.5)*distanceY[j]/4
                    spreadData =  (distanceY[j],minSize,maxSize)
                    n0 = ((distanceY[j]/maxSize)+(distanceY[j]/minSize))/2         
                    r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
                    n = round(n) + 1
                    r = round(r,4)                    
                    if j == 5 :
                        r = round(1/r,4)    # flip progression for top segment (fine at top)
                    gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = 1/r)
                elif j == 1 or j == 3: # horizontal cohesive element row
                    # Cohesive interface strip -- single element thickness (2 nodes only)
                    gmsh.model.mesh.setTransfiniteCurve(lineNumber, 2, meshType = "Progression", coef = 1)
                elif j == 4: 
                    # Polymer interlayer row -- capped at 11 elements, fine resolution
                    n=min(int(4*distanceY[j]/0.05 +1),11);
                    gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = 1)
                else: #vertical cohesive element rows
                    # Interior of adhesive layer -- uniform distribution
                    dist = min(lCohesive,D/3)
                    n = distanceY[j]/dist
                    n = round(n) + 1
                    gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = 1)
                                
    #create the horizontal node distribution
    # Compute widths of each X-band
    distanceX = []
    for z in range(len(X)-1):
            distanceX.append(X[z+1] - X[z])
    
    lCohesive = lcohesive_hor   # switch to horizontal cohesive element size
    # horizontal node distriubtion
    # Assign transfinite seeding to every horizontal line in the structured grid
    for i in range(len(Y)):
        for j in range(len(X)-1):
            lineNumber = i*100 + j+1
            if j == 0: # mesh before the crack -- graded from left boundary toward first groove
                minSize = lCohesive
                maxSize = 0.5                   
                spreadData =  (distanceX[j],minSize,maxSize)
                n0 = ((distanceX[j]/maxSize)+(distanceX[j]/minSize))/2         
                r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
                n = round(n) + 1
                r = round(1/r,4)    # flip: fine elements near the crack tip
                gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = r)                
            elif j+1 > 2 +4*numbFeatures:
                # Last segment: graded from last groove to the right boundary
                minSize = lCohesive
                maxSize = 0.5                   
                spreadData =  (distanceX[j],minSize,maxSize)
                n0 = ((distanceX[j]/maxSize)+(distanceX[j]/minSize))/2         
                r, n = fsolve(equations,[1.05,n0],args=spreadData,xtol=1e-6)
                n = round(n) + 1
                r = round(r,4)                                          
                gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = r) 
            elif j%2 == 0: #distribution when we have the vertical cohesive elements
                # Thin cohesive interface strip -- single element (2 nodes)
                gmsh.model.mesh.setTransfiniteCurve(lineNumber, 2, meshType = "Progression", coef = 1)
            else: #when we have the vertical cohesive elements
                # Interior groove or plateau -- uniform distribution
                n = distanceX[j]/lCohesive
                n = round(n) + 1
                gmsh.model.mesh.setTransfiniteCurve(lineNumber, n, meshType = "Progression", coef = 1)
                   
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
            
    # Combine structured exploitable and unstructured surfaces
    allSurfaces = np.append(allExploit,surfaceNotStruc)
    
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
        edgesList = np.append(edgesList,[2003+4*i,2005+4*i])   # two edge strips per groove
        grooveList = np.append(grooveList,1004+4*i)             # one groove surface per feature
        plateauList = np.append(plateauList,3002+4*(i+1))       # one plateau surface per feature
    if NoGroove == 1:
        # Add the closing plateau that has no matching groove
        plateauList = np.append(plateauList,3002+4*numbFeatures+1)
    
    cohesiveElements = np.append(plateauList,grooveList)
    gr2 = gmsh.model.addPhysicalGroup(2, cohesiveElements, 10002)
    gmsh.model.setPhysicalName(10002, gr2, "COHESIVEHOR")   # horizontal cohesive elements
    
    gr5 = gmsh.model.addPhysicalGroup(2, edgesList, 10005)
    gmsh.model.setPhysicalName(10005, gr5, "COHESIVEVER")   # vertical cohesive elements (groove edges)
    
    #bottom adherend
    # Collect all surfaces belonging to the bottom adherend
    bottomadherend = []
    topadherend = []
    plateauList = np.append(3002,plateauList)   # prepend the first plateau (before patterned zone)
    for i in range(len(X)-1):
        bottomadherend = np.append(bottomadherend,i+1)          # bottom grid row
        topadherend = np.append(topadherend,5000+i+1)           # top grid row
    for i in range(len(plateauList)):
        # Add the two adherend rows directly below each plateau cohesive surface
        bottomadherend = np.append(bottomadherend,[plateauList[i]-2000,plateauList[i]-1000])
    bottomadherend = np.append(bottomadherend,[1001,2001])   # add the pre-crack cells
    gr3 = gmsh.model.addPhysicalGroup(2, bottomadherend, 10003)
    gmsh.model.setPhysicalName(10003, gr3, "BOTTOMADHEREND")
    
    #top adherend
    # Collect all surfaces belonging to the top adherend
    interlayer = []
    polymer=[]
    for i in range(len(edgesList)):
        # Add the surfaces two Y-bands above each vertical cohesive edge strip
        interlayer = np.append(interlayer,edgesList[i]+2000)
    for i in range(len(grooveList)):
        # Add the surfaces one and three Y-bands above each groove surface
        interlayer = np.append(interlayer,[grooveList[i]+1000,grooveList[i]+3000])
        # The middle Y-band above each groove belongs to the polymer group
        polymer = np.append(polymer,[grooveList[i]+2000])
    for i in range(len(plateauList)):
        # Add the surface one Y-band above each plateau cohesive surface
        interlayer = np.append(interlayer,plateauList[i]+1000)
    topadherend = np.append(topadherend,5001)   # add the right-end top cell
    interlayer= np.append(interlayer,4001)       # add the right-end interlayer cell
    gr4 = gmsh.model.addPhysicalGroup(2, topadherend, 10004)
    gmsh.model.setPhysicalName(10004, gr4, "TOPADHEREND") 
    
    # Polymer (groove filler) surfaces
    gr6 = gmsh.model.addPhysicalGroup(2, polymer, 10006)
    gmsh.model.setPhysicalName(10006, gr6, "POLYMER")
    # Interlayer surfaces (regions between groove edges and the top adherend)
    gr7 = gmsh.model.addPhysicalGroup(2, interlayer, 10007)
    gmsh.model.setPhysicalName(10007, gr7, "INTERLAYER")
    # Right-edge boundary lines (for applying clamped end boundary conditions)
    gr8 = gmsh.model.addPhysicalGroup(1, rightEdge, 10008)
    gmsh.model.setPhysicalName(10008, gr8, "ENDBEAM") 
    
    #generate the model
    gmsh.model.mesh.generate(2)     # generate 2D mesh
    gmsh.model.mesh.recombine()     # recombine triangles into quads where possible
    gmsh.model.geo.synchronize()  

    # Write the mesh to an Abaqus input file
    nameFile = "actualINPUT" + str(jobnummer) + ".inp"
    gmsh.write(nameFile)
    print(nameFile)

    # if '-nopopup' not in sys.argv:
    #          gmsh.fltk.run()
        
    gmsh.finalize()
