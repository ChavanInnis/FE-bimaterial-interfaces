# -*- coding: utf-8 -*-
"""
Created on Tue Oct 22 15:52:01 2024

@author: cvaninnis
"""

import math
import numpy as np

def elemConnectiv(elementSet,nameSet,file):
    # Writes bulk element connectivity (triangles CPE3 and/or quads CPE4R) to the Abaqus .inp file.
    # Sorts elements by type, then writes the appropriate *ELEMENT block and a combined *ELSET.
    #
    # Arguments:
    #   elementSet : Abaqus element set object (iterable of elements with .connectivity and .label)
    #   nameSet    : string name for the Abaqus element set
    #   file       : open file handle to write into
    triElem = [0, 0, 0, 0]         # accumulator for triangular elements (initialised with dummy row)
    quadElem= [0, 0, 0, 0, 0]      # accumulator for quadrilateral elements (initialised with dummy row)
    totTri = 0
    totQuad = 0
    istri = 0       # flag: at least one triangle found
    isquad = 0      # flag: at least one quad found
    for i in elementSet:
        connect = np.asarray(i.connectivity)+1      # convert 0-based to 1-based node IDs
        name = i.label
        length = len(connect)
        if length==3:
            istri = 1
            whole = [name, connect[0], connect[1], connect[2]]
            triElem = np.vstack((triElem, whole))
            totTri = totTri +1
        else:
            isquad = 1
            whole = [name, connect[0], connect[1], connect[2], connect[3]]
            quadElem = np.vstack((quadElem, whole))
            totQuad = totQuad +1
    
    # Write triangular elements (CPE3) if any were found
    if istri!=0:        
        file.write("*ELEMENT, TYPE=CPE3, ELSET=" + nameSet + "Tri" + "\n")
        for j in range(totTri):
            file.write(str(triElem[j+1][0]) + ", " + str(triElem[j+1][1]) + ", " + str(triElem[j+1][2]) + ", " + str(triElem[j+1][3]) + "\n"  )
    
    # Write quadrilateral elements (CPE4R) if any were found
    if isquad != 0:
        file.write("*ELEMENT, TYPE=CPE4R, ELSET=" + nameSet + "Quad" + "\n")
        for j in range(totQuad):
            file.write(str(quadElem[j+1][0]) + ", " + str(quadElem[j+1][1]) + ", " + str(quadElem[j+1][2]) + ", " + str(quadElem[j+1][3]) + ", " + str(quadElem[j+1][4])+ "\n"  )
    
    # Write the combined *ELSET that groups the sub-sets above
    if isquad == 0 and istri==1:
        file.write("*ELSET, ELSET=" + nameSet + "\n")
        file.write(nameSet + "Tri \n")
    elif istri == 0 and isquad==1:
        file.write("*ELSET, ELSET=" + nameSet + "\n")
        file.write(nameSet + "Quad \n")
    else:
       file.write("*ELSET, ELSET=" + nameSet +"\n") 
       file.write(nameSet + "Tri, " + nameSet + "Quad \n")

def elemConnectivCohesive(elementSet,nameSet,file,orientation,nameModel):
    # Writes cohesive element connectivity (COH2D4) to the Abaqus .inp file.
    # The node ordering depends on orientation:
    #   orientation == 1  : vertical cohesive elements -- nodes reordered as [2,3,0,1]
    #   otherwise         : horizontal cohesive elements -- nodes sorted by (y, x) coordinates
    #                       to ensure consistent bottom-to-top ordering required by Abaqus.
    #
    # Arguments:
    #   elementSet : Abaqus element set object
    #   nameSet    : string name for the Abaqus element set
    #   file       : open file handle to write into
    #   orientation: 0 or 2 = horizontal; 1 = vertical
    #   nameModel  : name of the Abaqus model (used to look up node coordinates)
    file.write("*ELEMENT, TYPE=COH2D4, ELSET=" + nameSet + "\n")
    for i in elementSet:
        connect = np.asarray(i.connectivity)+1  # convert 0-based to 1-based node IDs
        name = i.label
        if orientation==1:
            # Vertical cohesive elements: swap node pairs to satisfy Abaqus normal convention
            file.write(str(name) + ", " + str(connect[2]) + ", " + str(connect[3])+ ", " + str(connect[0])+ ", " + str(connect[1]) + "\n")
        else:
            # Horizontal cohesive elements: sort the 4 nodes by (y then x) coordinate
            # so that the bottom pair comes first, ensuring correct traction direction
            valuesNode = np.array([0,0,0])
            for nodeNumber in connect:
                nodeNumber = nodeNumber-1   # back to 0-based index for Abaqus lookup
                myNode = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10001'].nodes[nodeNumber]
                valuesNode=np.vstack((valuesNode,[nodeNumber+1,myNode.coordinates[0],myNode.coordinates[1]]))
            valuesNode = valuesNode[1:]     # drop the dummy first row
            # Sort by x (col 1) first, then by y (col 2) as primary key -- bottom nodes first
            valuesNode= valuesNode[np.lexsort((valuesNode[:,1],valuesNode[:,2]))]
            file.write(str(name) + ", " + str(int(valuesNode[0,0])) + ", " + str(int(valuesNode[1,0]))+ ", " + str(int(valuesNode[3,0]))+ ", " + str(int(valuesNode[2,0])) + "\n")
                 
def writeNodeSet(nodeSet, name, file):
    # Writes an Abaqus *NSET block for a given set of nodes, up to 15 nodes per line.
    #
    # Arguments:
    #   nodeSet : Abaqus node set object (iterable with .label)
    #   name    : string name for the *NSET
    #   file    : open file handle to write into
        a=0
        file.write("*NSET, NSET=" + name + "\n")
        for i in nodeSet:
            if a <15:
                file.write(str(i.label) +", ")
                a = a+1
            else:
                file.write(str(i.label) +"\n")
                a = 0

def constitutiveLawElastic(properties,materialName,file):
    # Writes a linear elastic *MATERIAL block to the Abaqus .inp file.
    #
    # Arguments:
    #   properties   : [E, nu] -- Young's modulus and Poisson's ratio
    #   materialName : string name for the Abaqus material
    #   file         : open file handle to write into
    if len(properties)>2:
        print('Error: too much material properties - wrong law')
    file.write("*MATERIAL, NAME= " + materialName +"\n")
    file.write("*ELASTIC \n")
    file.write(str(properties[0])+", "+str(properties[1])+"\n")

def cohesiveLawProperties(GI,GII,scI,scII,materialName,file):
    # Writes a cohesive material *MATERIAL block to the Abaqus .inp file.
    # Uses a QUADS damage initiation criterion and linear energy-based damage evolution.
    #
    # Arguments:
    #   GI, GII      : Mode I and Mode II fracture energies [mJ/mm²]
    #   scI, scII    : Mode I and Mode II cohesive strengths [MPa]
    #   materialName : string name for the Abaqus material
    #   file         : open file handle to write into
    file.write("*Material, NAME= " + materialName +"\n")
    file.write("*ELASTIC, TYPE=TRACTION  \n")
    file.write("1E+6, 1E+6, 1E+6 \n")   # high penalty stiffness (traction-separation)
    file.write("*DAMAGE INITIATION, CRITERION=QUADS \n")
    file.write(str(scI) + ", " + str(scII) + "," + str(scII) + "\n") 
    file.write("*DAMAGE EVOLUTION, TYPE=ENERGY, SOFTENING = LINEAR\n")
    file.write(str(GI) + "\n") 

def createBoundaryTop(K,nodeSet,xRef,yRef,E,file):
    # Applies the homogeneous (mode I) Williams displacement field to the top semi-circle boundary.
    # Uses the plane-strain near-tip field for a homogeneous material.
    #
    # Arguments:
    #   K       : applied stress intensity factor [MPa.mm^0.5]
    #   nodeSet : Abaqus node set of the top arc boundary
    #   xRef    : x-coordinate of the crack tip (reference point)
    #   yRef    : y-coordinate of the crack tip
    #   E       : Young's modulus of the material
    #   file    : open file handle to write into
    mu = E/(2*(1+0.3))      # shear modulus (nu=0.3 assumed)
    k = 3-4*0.3             # Kolosov constant for plane strain
    for i in nodeSet:
        x = i.coordinates[0]
        y = i.coordinates[1]
        distance = ((x-xRef)**2+(y-yRef)**2)**0.5   # radial distance from crack tip
        if x-xRef != 0.0:
            theta = math.atan((y-yRef)/(x-xRef))
            if theta<0:
                theta = theta + math.pi     # map to upper half-plane (0, pi)
            if theta ==0 and x-xRef<0:
                theta = math.pi
        else:
            theta = math.pi/2               # directly above the crack tip
        # Williams mode I displacement field
        ux = K/(2*mu)*(distance/(2*math.pi))**0.5*math.cos(theta/2)*(k-1+2*(math.sin(theta/2))**2)
        uy = K/(2*mu)*(distance/(2*math.pi))**0.5*math.sin(theta/2)*(k+1-2*(math.cos(theta/2))**2)
        if abs(ux)<1e-8:
            ux = 0  # suppress negligible values to keep the .inp file clean
        if abs(uy)<1e-8:
            uy = 0        
        file.write("*Boundary\n")   
        file.write(str(i.label) + ", 1, 1, " + str(ux) +"\n")
        file.write(str(i.label) + ", 2, 2, " + str(uy)+ "\n")

def createBoundaryTopBi(K,nodeSet,xRef,yRef,Etop,Ebot,file):
    # Applies the bimaterial (interfacial) Williams displacement field to the top semi-circle boundary.
    # Uses the complex stress intensity factor formulation for a bi-material interface crack.
    #
    # Arguments:
    #   K            : applied stress intensity factor magnitude
    #   nodeSet      : Abaqus node set of the top arc boundary
    #   xRef, yRef   : crack tip coordinates
    #   Etop, Ebot   : Young's moduli of the top and bottom materials
    #   file         : open file handle to write into
    mu1 = Ebot/(2*(1+0.3)) #bottom shear modulus
    mu2 = Etop/(2*(1+0.3)) #top shear modulus
    mu = min(mu1,mu2)
    
    # Dundurs parameter beta (mismatch in bulk modulus) and oscillation index epsilon
    beta = 0.5*(mu2*(1-0.6)-mu1*(1-0.6))/(mu2*(1-0.3)+mu1*(1-0.3))
    epsilon = 1/(2*math.pi)*np.log((1-beta)/(1+beta)) 
    
    k = 3-4*0.3     # Kolosov constant for plane strain (nu=0.3 assumed)
    
    for i in nodeSet:
        x = i.coordinates[0]
        y = i.coordinates[1]
        distance = ((x-xRef)**2+(y-yRef)**2)**0.5
        phi = 0     # phase angle set to zero (pure mode I loading)
        if x-xRef != 0.0:
            theta = math.atan((y-yRef)/(x-xRef))
            if theta<0:
                theta = theta + math.pi     # map to upper half-plane (0, pi)
            if theta ==0 and x-xRef<0:
                theta = math.pi
        else:
            theta = math.pi/2
        # Bimaterial near-tip displacement field (complex form)
        term1 = k * np.exp(1j * theta / 2 + epsilon * (theta - np.pi) - 1j * phi)
        div = 1 - 1j * 2 * epsilon
        term1 = term1 / div
        term2 = -np.exp(-1j * theta / 2 - epsilon * (theta - np.pi) - 1j * phi)
        term2 = term2 / div
        term3 = np.exp(1j * theta / 2 + epsilon * (theta - np.pi) + 1j * phi)
        term3 = -1j * np.sin(theta) * term3
        term0 = K / (2 * mu) * np.sqrt(distance / (2 * np.pi)) * 1 / np.cosh(np.pi * epsilon)
        utot = term0 * (term1 + term2 + term3)                
        ux = utot.real
        uy = utot.imag
        
        if abs(ux)<1e-8:
            ux = 0
        if abs(uy)<1e-8:
            uy = 0        
        file.write("*Boundary\n")   
        file.write(str(i.label) + ", 1, 1, " + str(ux) +"\n")
        file.write(str(i.label) + ", 2, 2, " + str(uy)+ "\n")

def createBoundaryBottom(K,nodeSet,xRef,yRef,E,file):
    # Applies the homogeneous (mode I) Williams displacement field to the bottom semi-circle boundary.
    # Mirrors createBoundaryTop but uses negative theta (below the crack plane).
    #
    # Arguments: same as createBoundaryTop
    mu = E/(2*(1+0.3))
    k = 3-4*0.3
    
    for i in nodeSet:
        x = i.coordinates[0]
        y = i.coordinates[1]
        distance = ((x-xRef)**2+(y-yRef)**2)**0.5
        if x-xRef != 0.0:
            theta = math.atan((y-yRef)/(x-xRef))
            if theta>0:
                theta = theta - math.pi     # map to lower half-plane (-pi, 0)
            if theta == 0 and x-xRef<0:
                theta = math.pi
        else:
            theta = -math.pi/2              # directly below the crack tip

        ux = K/(2*mu)*(distance/(2*math.pi))**0.5*math.cos(theta/2)*(k-1+2*(math.sin(theta/2))**2)
        uy = K/(2*mu)*(distance/(2*math.pi))**0.5*math.sin(theta/2)*(k+1-2*(math.cos(theta/2))**2)
        if abs(ux)<1e-8:
            ux = 0
        if abs(uy)<1e-8:
            uy = 0 
        file.write("*Boundary\n") 
        file.write(str(i.label) +  ", 1, 1, " + str(ux)+ "\n")
        file.write(str(i.label) +  ", 2, 2, " + str(uy)+ "\n")
    
def createBoundaryBottomBi(K,nodeSet,xRef,yRef,Etop,Ebot,file):
    # Applies the bimaterial Williams displacement field to the bottom semi-circle boundary.
    # Mirrors createBoundaryTopBi but uses negative theta convention for the lower half-plane.
    #
    # Arguments: same as createBoundaryTopBi
    mu1 = Ebot/(2*(1+0.3)) #bottom shear modulus
    mu2 = Etop/(2*(1+0.3)) #top shear modulus
    mu = min(mu1,mu2)
    
    # Dundurs parameter beta and oscillation index epsilon (same as top boundary)
    beta = 0.5*(mu2*(1-0.6)-mu1*(1-0.6))/(mu2*(1-0.3)+mu1*(1-0.3))
    epsilon = 1/(2*math.pi)*np.log((1-beta)/(1+beta))  
    
    k = 3-4*0.3
    for i in nodeSet:
        x = i.coordinates[0]
        y = i.coordinates[1]
        distance = ((x-xRef)**2+(y-yRef)**2)**0.5
        phi = -epsilon*math.log(0.01/distance)
        phi = 0     # phase angle set to zero
        if x-xRef != 0.0:
            theta = math.atan((y-yRef)/(x-xRef))
            if theta>0:
                theta = theta - math.pi     # map to lower half-plane (-pi, 0)
            if theta == 0 and x-xRef<0:
                theta = -math.pi
        else:
            theta = -math.pi/2
        # Bimaterial near-tip displacement field (complex form, lower half-plane convention)
        term1 = k * np.exp(1j * theta / 2 + epsilon * (theta - np.pi) - 1j * phi)
        div = 1 - 1j * 2 * epsilon
        term1 = term1 / div
        term2 = -np.exp(-1j * theta / 2 - epsilon * (theta - np.pi) - 1j * phi)
        term2 = term2 / div
        term3 = np.exp(1j * theta / 2 + epsilon * (theta - np.pi) + 1j * phi)
        term3 = -1j * np.sin(theta) * term3
        term0 = K / (2 * mu) * np.sqrt(distance / (2 * np.pi)) * 1 / np.cosh(np.pi * epsilon)
        utot = term0 * (term1 + term2 + term3)                
        ux = utot.real
        uy = utot.imag
        
        if abs(ux)<1e-8:
            ux = 0
        if abs(uy)<1e-8:
            uy = 0        
        file.write("*Boundary\n")   
        file.write(str(i.label) + ", 1, 1, " + str(ux) +"\n")
        file.write(str(i.label) + ", 2, 2, " + str(uy)+ "\n")
               

def createINP():
    # Main function: reads PropertiesModel.txt, loads the GMSH-generated mesh into Abaqus,
    # and writes a complete Abaqus .inp file for the SSY model.
    # The SSY boundary conditions are applied as prescribed displacements on the outer
    # semi-circle using the (bi-material) Williams near-tip field evaluated at K = 1.5*Kc.
    propertiesName = "PropertiesModel.txt"
    fileProp = open(propertiesName,"r")
    properties = np.genfromtxt(propertiesName)
    # Read material and geometry parameters from PropertiesModel.txt
    material1 = properties[0:2]     # bottom adherend [E, nu]
    material2 = properties[2:4]     # top adherend [E, nu]
    cohesiveProp = properties[6:9]  # interface cohesive properties [GI, GII, scI]
    cohesiveProp2 = properties[9:12] # bulk cohesive properties [GI, GII, scI]
    geometricParam = properties[12:18]
    fileProp.close()
        
    #bottom adherend
    nameBottom = "BOTTOM-ADHEREND"
    Ebot = material1[0]
    #top adherend
    nameTop = "TOP-ADHEREND"
    Etop = material2[0]
    # Unpack geometric parameters
    hbot = geometricParam[0]    # bottom adherend thickness
    htop = geometricParam[1]    # top adherend thickness
    D = geometricParam[3]       # groove depth
    W = geometricParam[5]       # groove width
    S = geometricParam[4]       # plateau spacing
    
    # Interface cohesive properties
    GI = cohesiveProp[0]
    GII = cohesiveProp[1]
    scI= cohesiveProp[2]
    scII = scI      # mode II strength assumed equal to mode I
    
    # Bulk (polymer) cohesive properties
    GIp = cohesiveProp2[0]
    GIIp = cohesiveProp2[1]
    scIp= cohesiveProp2[2]
    scIIp = scIp
       
    nameModel = "actualINPUT"
    inputFile = nameModel + ".inp"
    
    # Build descriptive output file name encoding all key parameters
    modelName = "SSY_Etop-"+ str(int(Etop/1000)) + "_Ebot_" + str(int(Ebot/1000)) 
    modelName += "_D_" + str(int(1000*D)) + "_L_" + str(int(1000*W))
    modelName += "_S_" + str(int(1000*S)) + "_Grat_" + str(int(100*GIp/GI))
    modelName += "_scrat_" + str(int(100*scIp/scI))
    outputFile = modelName + ".inp"
    finalFile = open(outputFile,"w+")
    #load the inp file in Abaqus
    mdb.ModelFromInputFile(nameModel,inputFile)
    
    # Write model description header comments
    finalFile.write("***** MODEL DECRIPTION ***** \n")
    finalFile.write("** This INP is for a DCB model of a joint with grooves - crack only follows the grooves \n")
    finalFile.write("** The grooves dimensions are: depth = " + str(D) + "µm; spacing = " + str(S) + "µm; width = " + str(S) + "µm \n")
    finalFile.write("** Bottom adherend \n")
    finalFile.write("** thicknes h1 = " + str(hbot) + " mm; E = " + str(int(Ebot/1000)) + "GPa \n")
    finalFile.write("** Top adherend \n")
    finalFile.write("** thicknes h2 = " + str(htop) + " mm; E = " + str(int(Etop/1000)) + "GPa \n")
    finalFile.write("** Cohesive zone properties\n")
    finalFile.write("** Mode I: strength = " + str(int(scI)) + " MPa; energy = " + str(round(GI,2)*1000) + " J/m² \n")
    finalFile.write("** Mode II: strength = " + str(int(scII)) + " MPa; energy = " + str(round(GII,2)*1000) + " J/m² \n")
    finalFile.write("************************** \n")
    
    #create the nodes
    # Write all nodes from the ALL physical group (covers the entire mesh)
    nodesAll = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10001'].nodes
    finalFile.write("**Define all the nodes \n")
    finalFile.write("*NODE \n")
    # nodeTip = 0
    # nodeTip2=0
    for i in nodesAll:
       finalFile.write(str(i.label) + ", " + str(i.coordinates[0]) + ", " + str(i.coordinates[1]) + "\n")
           

    #create the different element sets
    #create the element set of the bottom adherend
    finalFile.write("** Define the element sets \n")
    # Bottom adherend bulk elements
    elementsBottom = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10003'].elements       
    elemConnectiv(elementsBottom,nameBottom,finalFile)
    
    # Top adherend bulk elements
    elementsTop = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10004'].elements       
    elemConnectiv(elementsTop,nameTop,finalFile)
     
    # Horizontal cohesive elements -- split into 3 sub-groups (plateau, arc-bridge, first groove)
    elementsCohesive = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10002'].elements       
    elemConnectivCohesive(elementsCohesive,"COHESIVEHOR1",finalFile,0,nameModel)
    
    elementsCohesive = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10010'].elements       
    elemConnectivCohesive(elementsCohesive,"COHESIVEHOR2",finalFile,0,nameModel)
    
    elementsCohesive = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10011'].elements       
    elemConnectivCohesive(elementsCohesive,"COHESIVEHOR3",finalFile,2,nameModel)
    
    # Vertical cohesive elements at groove edges
    elementsCohesive = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10005'].elements       
    elemConnectivCohesive(elementsCohesive,"COHESIVEVER",finalFile,1,nameModel)
    
    # Polymer (groove filler) cohesive elements
    elementsCohesive = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10006'].elements       
    elemConnectivCohesive(elementsCohesive,"COHESIVEPOL",finalFile,2,nameModel)
    # Combine the three horizontal cohesive sub-groups into one set
    finalFile.write("*ELSET, ELSET=COHESIVEHOR \n") 
    finalFile.write("COHESIVEHOR1,COHESIVEHOR2,COHESIVEHOR3 \n")
    # All horizontal cohesive elements (interface + polymer)
    finalFile.write("*ELSET, ELSET=COHESIVEHORIZONTAL \n") 
    finalFile.write("COHESIVEHOR,COHESIVEPOL \n")
    # All interface cohesive elements (horizontal + vertical)
    finalFile.write("*ELSET, ELSET=COHESIVEINT \n") 
    finalFile.write("COHESIVEHOR,COHESIVEVER \n")
    

    #Define the node sets for the BC
    # Extract nodes on the top and bottom circle arcs for SSY boundary condition application
    finalFile.write("**Define the nodes to apply boundary conditions\n")   
    
    TOPcircle = mdb.models[nameModel].rootAssembly.sets['PHYSICALLINE10009'].nodes
    writeNodeSet(TOPcircle, "TOPCIRCLE", finalFile)
    finalFile.write('\n')
    
    BOTcircle = mdb.models[nameModel].rootAssembly.sets['PHYSICALLINE10008'].nodes
    writeNodeSet(BOTcircle, "BOTTOMCIRCLE", finalFile)  
    finalFile.write('\n')
    
    #Define the section
    finalFile.write("**********************************\n")
    finalFile.write("**Define the sections \n")
    finalFile.write("*SOLID SECTION, ELSET=" + nameBottom + ", MATERIAL=MATERIAL-BOTTOM \n")
    finalFile.write("1., \n")   # unit out-of-plane thickness
    finalFile.write("*SOLID SECTION, ELSET=" + nameTop + ", MATERIAL=MATERIAL-TOP \n")
    finalFile.write("1., \n")
    finalFile.write("*COHESIVE SECTION, ELSET=COHESIVEINT, controls=CONTROLCOHESIVE, material=MATERIAL-COHESIVEINT, response=TRACTION SEPARATION \n")
    finalFile.write(", 1 \n")
    finalFile.write("*COHESIVE SECTION, ELSET=COHESIVEPOL, controls=CONTROLCOHESIVE, material=MATERIAL-COHESIVEPOL, response=TRACTION SEPARATION \n")
    finalFile.write(", 1 \n")
    
    #Define element controls
    finalFile.write("**********************************\n")
    finalFile.write("*SECTION CONTROLS, NAME=CONTROLCOHESIVE, VISCOSITY=1e-05 \n")  # small viscosity regularisation
    finalFile.write("1., 1., 1. \n")
    
    #Define the materials
    finalFile.write("**********************************\n")
    constitutiveLawElastic(material1,"MATERIAL-BOTTOM",finalFile)
    finalFile.write("*** \n")
    constitutiveLawElastic(material2,"MATERIAL-TOP",finalFile)
    finalFile.write("*** \n")
    cohesiveLawProperties(GI,GII,scI,scII,"MATERIAL-COHESIVEINT",finalFile)
    finalFile.write("*** \n")
    cohesiveLawProperties(GIp,GIIp,scIp,scIIp,"MATERIAL-COHESIVEPOL",finalFile)
    
    # Compute the applied stress intensity factor K for the SSY boundary conditions.
    # K is set to 1.5 * Kc where Kc is estimated from the bulk cohesive fracture energy GIp.
    # For a bimaterial interface, the effective modulus uses Dundurs parameter beta.
    mu1 = Ebot/(2*(1+0.3))
    mu2 = Etop/(2*(1+0.3))
    beta = 0.5*(mu2*(1-0.6)-mu1*(1-0.6))/(mu1*(1-0.3)+mu2*(1-0.3))
    Kfactor = (GIp/(2*(1-beta**2)) * 1/((1-0.3**2)/Ebot + (1-0.3**2)/Etop))**0.5
    Kfactor = 1.5*Kfactor   # apply 50% overload to ensure crack propagation
    
    if Etop == Ebot:
        # Homogeneous material: use the standard plane-strain K expression
        Kfactor = (GIp*Etop/(1-0.3**2))**0.5
        Kfactor = 1.5*Kfactor
    #Define the step
    finalFile.write("**\n")
    finalFile.write("**STEP\n")
    finalFile.write("*Step, name=STEP-1, nlgeom=YES, inc=1000 \n")
    finalFile.write("*Static \n")
    # Initial increment = Kfactor/50, max = Kfactor, min = 1e-7, target = Kfactor/20
    finalFile.write(str(round(Kfactor/50,1)) + ", " + str(round(Kfactor,1)) + ", 1e-7, " + str(round(Kfactor/20,1)) + "\n") 
    finalFile.write("** \n")
    finalFile.write("**Applying maximum DCB opening\n")
    # Apply Williams displacement field as prescribed BCs on the outer circle
    finalFile.write("*BOUNDARY \n")
    createBoundaryTopBi(Kfactor,TOPcircle,0,0,Etop,Ebot,finalFile)    # top arc
    createBoundaryBottomBi(Kfactor,BOTcircle,0,0,Etop,Ebot,finalFile) # bottom arc
    finalFile.write("*CONTROLS,  PARAMETERS=TIME INCREMENTATION \n")
    finalFile.write(",,,,,,,10 \n")
    finalFile.write("*CONTROLS,  PARAMETERS=FIELD \n")
    finalFile.write(", 0.02 \n")
    finalFile.write("** FIELD OUTPUT: F-Output-1 \n")
    finalFile.write("*Output, field, frequency=1\n")
    finalFile.write("*Node Output \n")
    finalFile.write("RF, U \n")
    finalFile.write("*Element Output, directions=YES \n")
    finalFile.write("DMICRT, LE, MMIXDME, MMIXDMI, S, SDEG, STATUS\n") 
    finalFile.write("** HISTORY OUTPUT: H-Output-1 \n")
    finalFile.write("*Output, history, variable=PRESELECT, frequency=1 \n")
    finalFile.write("** \n")
    finalFile.write("*End Step \n")
    
    finalFile.close()
  
createINP()

    
    
    
    
    
         
    
        
