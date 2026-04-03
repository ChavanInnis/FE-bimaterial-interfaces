# -*- coding: utf-8 -*-
"""
Created on Tue Oct 22 15:52:01 2024

@author: cvaninnis
"""
import numpy as np

def elemConnectiv(elementSet,nameSet,file):
    # Writes bulk element connectivity (triangles CPE3 and/or quads CPE4R) to the Abaqus .inp file.
    # Sorts elements by type, writes the appropriate *ELEMENT blocks, then writes a combined *ELSET.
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
        connect = np.asarray(i.connectivity)+1  # convert 0-based to 1-based node IDs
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
    
    # Write the combined *ELSET grouping the sub-sets above
    if isquad == 0 and istri==1:
        file.write("*ELSET, ELSET=" + nameSet + "\n")
        file.write(nameSet + "Tri \n")
    elif istri == 0 and isquad==1:
        file.write("*ELSET, ELSET=" + nameSet + "\n")
        file.write(nameSet + "Quad \n")
    else:
       file.write("*ELSET, ELSET=" + nameSet +"\n") 
       file.write(nameSet + "Tri, " + nameSet + "Quad \n")

def elemConnectivCohesive(elementSet,nameSet,file,orientation):
    # Writes cohesive element connectivity (COH2D4) to the Abaqus .inp file.
    # The node ordering depends on orientation to satisfy Abaqus normal convention:
    #   orientation == 0 or 2 : horizontal cohesive -- nodes reordered as [3,0,1,2]
    #   orientation == 1       : vertical cohesive   -- nodes reordered as [2,3,0,1]
    #
    # Arguments:
    #   elementSet  : Abaqus element set object
    #   nameSet     : string name for the Abaqus element set
    #   file        : open file handle to write into
    #   orientation : 0 or 2 = horizontal; 1 = vertical
    file.write("*ELEMENT, TYPE=COH2D4, ELSET=" + nameSet + "\n")
    for i in elementSet:
        connect = np.asarray(i.connectivity)+1  # convert 0-based to 1-based node IDs
        name = i.label
        if orientation ==0:
            # Horizontal cohesive (bottom-to-top): reorder to satisfy Abaqus traction direction
            file.write(str(name) + ", " + str(connect[3]) + ", " + str(connect[0])+ ", " + str(connect[1])+ ", " + str(connect[2]) + "\n")
            print(0)
        elif orientation ==2:
            # Horizontal cohesive (polymer zone): same reordering as orientation 0
            file.write(str(name) + ", " + str(connect[3]) + ", " + str(connect[0])+ ", " + str(connect[1])+ ", " + str(connect[2]) + "\n")
            print(2)
        else:
            # Vertical cohesive (groove edges): swap node pairs for correct normal direction
            file.write(str(name) + ", " + str(connect[2]) + ", " + str(connect[3])+ ", " + str(connect[0])+ ", " + str(connect[1]) + "\n")
            
      
def writeNodeSet(nodeSet, name, file):
    # Writes an Abaqus *NSET block, up to 15 nodes per line.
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
    # Uses a QUADS damage initiation criterion and power-law mixed-mode energy evolution.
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
    file.write("*DAMAGE EVOLUTION, TYPE=ENERGY, MIXED MODE BEHAVIOR = POWER LAW, power = 1 \n")
    file.write(str(GI) + ", " + str(GII) + "," + str(GII) + "\n") 

def createINP():
    # Main function: reads PropertiesModel.txt, loads the GMSH-generated mesh into Abaqus,
    # and writes a complete Abaqus .inp file for the DCB model.
    # The DCB loading is applied via a control node using Abaqus user elements (U1, U2)
    # that enforce a crack-mouth opening displacement through the CONTROLNODE.
    propertiesName = "PropertiesModel.txt"
    fileProp = open(propertiesName,"r")
    properties = np.genfromtxt(propertiesName)
    # Read material and geometry parameters from PropertiesModel.txt
    material1 = properties[0:2]     # bottom adherend [E, nu]
    material2 = properties[2:4]     # top adherend [E, nu]
    material3 = properties[4:6]     # polymer interlayer [E, nu]
    cohesiveProp = properties[6:9]  # interface cohesive [GI, GII, scI]
    cohesiveProp2 = properties[9:12] # bulk cohesive [GI, GII, scI]
    geometricParam = properties[12:18]
    fileProp.close()
        
    #bottom adherend
    nameBottom = "BOTTOM-ADHEREND"
    Ebot = material1[0]
    #top adherend
    nameTop = "TOP-ADHEREND"
    Etop = material2[0]
    namePol = "POLYMER"
    Ep = material3[0]
    # Unpack geometric parameters
    hbot = geometricParam[0]    # bottom adherend thickness
    htop = geometricParam[1]    # top adherend thickness
    hp=geometricParam[2]        # polymer interlayer thickness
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
    modelName = "DCB_hbot-"+ str(int(hbot)) + "_Ebot_" + str(int(Ebot/1000)) 
    modelName += "_hlayer_" + str(int(1000*hp)) +"_Elayer_" + str(int(Ep/1000))
    modelName += "_D_" + str(int(1000*D)) + "_L" + str(int(1000*W))
    modelName += "_S_" + str(int(1000*S)) + "_Grat_" + str(int(100*(GIp/GI)))
    modelName += "_scrat_" + str(int(100*(scIp/scI)))
 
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
    # Write all nodes from the ALL physical group and identify key control nodes
    nodesAll = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10001'].nodes
    finalFile.write("**Define all the nodes \n")
    finalFile.write("*NODE \n")
    coordTopY = 0.0
    # nodeTip = 0
    # nodeTip2=0
    for i in nodesAll:
       finalFile.write(str(i.label) + ", " + str(i.coordinates[0]) + ", " + str(i.coordinates[1]) + "\n")
       # Identify the crack mouth nodes (x=0) for the loading control element
       if round(i.coordinates[0],2) == 0.00 and round(i.coordinates[1],2) == 0.00 :
           nodeBottom = i.label    # bottom crack mouth node
       elif round(i.coordinates[0],2) == 0.00 and round(i.coordinates[1],2) > coordTopY:
           nodeTop = i.label       # top crack mouth node (highest y at x=0)
           coordTopY = round(i.coordinates[1],2)
       # Identify the crack tip nodes at x=54mm for the crack-tip user element
       elif i.coordinates[0] == 54.0 and i.coordinates[1] == hbot:
           nodeTip = i.label       # crack tip node on the bottom adherend
       elif i.coordinates[0] == 54.0 and round(i.coordinates[1],3) == hbot+0.001:
           nodeTip2 = i.label      # crack tip node on the top adherend (one lcoh above)

    # Add a dummy control node at the origin (used by the U1/U2 user elements)
    finalFile.write("2000000, 0, 0 \n")

    #create the different element sets
    #create the element set of the bottom adherend
    finalFile.write("** Define the element sets \n")
    # Bottom adherend bulk elements
    elementsBottom = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10003'].elements       
    elemConnectiv(elementsBottom,nameBottom,finalFile)
    
    # Top adherend bulk elements
    elementsTop = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10004'].elements       
    elemConnectiv(elementsTop,nameTop,finalFile)
    
    # Polymer interlayer bulk elements
    elementsTop = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10007'].elements       
    elemConnectiv(elementsTop,namePol,finalFile)
    
    # Horizontal cohesive elements (plateau and groove rows)
    elementsCohesive = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10002'].elements       
    elemConnectivCohesive(elementsCohesive,"COHESIVEHOR",finalFile,0)
    
    # Vertical cohesive elements (groove edge strips)
    elementsCohesive = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10005'].elements       
    elemConnectivCohesive(elementsCohesive,"COHESIVEVER",finalFile,1)
    
    # Polymer cohesive elements
    elementsCohesive = mdb.models[nameModel].rootAssembly.sets['PHYSICALSURFACE10006'].elements       
    elemConnectivCohesive(elementsCohesive,"COHESIVEPOL",finalFile,2)
    # Combined cohesive sets for section assignment
    finalFile.write("*ELSET, ELSET=COHESIVEHORIZONTAL \n") 
    finalFile.write("COHESIVEHOR,COHESIVEPOL \n")
    finalFile.write("*ELSET, ELSET=COHESIVEINT \n") 
    finalFile.write("COHESIVEHOR,COHESIVEVER \n")
    
    # Define the two Abaqus user elements (U1, U2) used for DCB crack-mouth opening control.
    # U1 monitors relative crack-tip opening; U2 monitors relative crack-mouth opening.
    finalFile.write("**Definition of the first auxiliary element following Abaqus convention. \n")
    finalFile.write("*USER ELEMENT,NODES=3,TYPE=U1,LINEAR \n")
    finalFile.write("2 \n")
    finalFile.write("*MATRIX,TYPE=STIFFNESS \n")
    finalFile.write("1.e-10,0, 1 \n")
    finalFile.write("0.0,1.e-10, -1 \n")
    finalFile.write("0.0,1.e-10, 0 \n")
    finalFile.write("**Definition of the second auxiliary element following Abaqus convention. \n")
    finalFile.write("*USER ELEMENT,NODES=3,TYPE=U2,LINEAR \n")
    finalFile.write("2 \n")
    finalFile.write("*MATRIX,TYPE=STIFFNESS \n")
    finalFile.write("1.e-10,0.0, 0 \n")
    finalFile.write("0,1.e-10, 0 \n")
    finalFile.write("1,-1,1.e-10 \n")
    # U1 element connects the two crack-tip nodes to the control node
    finalFile.write("**List of control elements \n")
    finalFile.write("*ELEMENT,TYPE=U1,ELSET=control \n")
    finalFile.write("1000000, " +str(nodeTip2) + ", "  +str(nodeTip) +  ", 2000000 \n")
    # U2 element connects the two crack-mouth nodes to the control node
    finalFile.write("**2nd axiliary element \n")
    finalFile.write("*ELEMENT,TYPE=U2,ELSET=control \n")
    finalFile.write("1000001, " +str(nodeTop) + ", " +str(nodeBottom) + ", 2000000 \n")
    finalFile.write("*UEL PROPERTY,ELSET=control \n")

    #Define the node sets for the BC
    finalFile.write("**Define the nodes to apply boundary conditions\n")
    # Top and bottom crack-mouth nodes (loaded via CONTROLNODE)
    finalFile.write('*NSET, NSET=TOPBC \n')
    finalFile.write(str(nodeTop) + "\n")
    finalFile.write('*NSET, NSET=BOTTOMBC \n')
    finalFile.write(str(nodeBottom) + "\n") 
    # Control node (receives the applied crack-mouth opening force)
    finalFile.write("*NSET, NSET=CONTROLNODE \n")
    finalFile.write("2000000 \n")
    # Right-end clamped nodes
    endBeamNodes = mdb.models[nameModel].rootAssembly.sets['PHYSICALLINE10008'].nodes
    writeNodeSet(endBeamNodes, "RIGHT", finalFile)
    finalFile.write("\n")
    #Define the section
    finalFile.write("**********************************\n")
    finalFile.write("**Define the sections \n")
    finalFile.write("*SOLID SECTION, ELSET=" + nameBottom + ", MATERIAL=MATERIAL-BOTTOM \n")
    finalFile.write("20., \n")  # 20mm out-of-plane thickness
    finalFile.write("*SOLID SECTION, ELSET=" + nameTop + ", MATERIAL=MATERIAL-TOP \n")
    finalFile.write("20., \n")
    finalFile.write("*SOLID SECTION, ELSET=" + namePol + ", MATERIAL=MATERIAL-POLYMER \n")
    finalFile.write("20., \n")
    finalFile.write("*COHESIVE SECTION, ELSET=COHESIVEINT, controls=CONTROLCOHESIVE, material=MATERIAL-COHESIVEINT, response=TRACTION SEPARATION \n")
    finalFile.write(", 20 \n")
    finalFile.write("*COHESIVE SECTION, ELSET=COHESIVEPOL, controls=CONTROLCOHESIVE, material=MATERIAL-COHESIVEPOL, response=TRACTION SEPARATION \n")
    finalFile.write(", 20 \n")
    
    #Define element controls
    finalFile.write("**********************************\n")
    finalFile.write("*SECTION CONTROLS, NAME=CONTROLCOHESIVE, VISCOSITY=1e-05 \n")  # viscosity regularisation
    finalFile.write("1., 1., 1. \n")
    
    #Define the materials
    finalFile.write("**********************************\n")
    constitutiveLawElastic(material1,"MATERIAL-BOTTOM",finalFile)
    finalFile.write("*** \n")
    constitutiveLawElastic(material2,"MATERIAL-TOP",finalFile)
    finalFile.write("*** \n")
    constitutiveLawElastic(material3,"MATERIAL-POLYMER",finalFile)
    finalFile.write("*** \n")
    cohesiveLawProperties(GI,GII,scI,scII,"MATERIAL-COHESIVEINT",finalFile)
    finalFile.write("*** \n")
    cohesiveLawProperties(GIp,GIIp,scIp,scIIp,"MATERIAL-COHESIVEPOL",finalFile)
    
    #Initial boundary conditions
    # Clamp the right end of both adherends (no displacement in x or y)
    finalFile.write("**********************************\n")
    finalFile.write("**Initial Boundary conditions \n")
    finalFile.write("*BOUNDARY \n")
    finalFile.write("RIGHT, 1, 1 \n")
    finalFile.write("RIGHT, 2, 2 \n")
    
    #Define the step
    finalFile.write("**\n")
    finalFile.write("**STEP\n")
    finalFile.write("*Step, name=STEP-1, nlgeom=YES, inc=1000 \n")
    finalFile.write("*Static \n")
    finalFile.write("0.5, 100, 1e-8, 2\n")     # initial inc, total time, min inc, max inc
    finalFile.write("** \n")
    finalFile.write("**Applying maximum DCB opening\n")
    # Apply a vertical force on the control node to drive the crack-mouth opening
    finalFile.write("*CLOAD \n")
    finalFile.write("CONTROLNODE, 2, 10 \n")    # 10N applied in DOF 2 (vertical)
    finalFile.write("*CONTROLS,  PARAMETERS=TIME INCREMENTATION \n")
    finalFile.write(",,,,,,,10 \n")
    finalFile.write("** FIELD OUTPUT: F-Output-1 \n")
    finalFile.write("*Output, field, frequency=1\n")
    finalFile.write("*Node Output \n")
    finalFile.write("RF, U \n")
    finalFile.write("*Element Output, directions=YES \n")
    finalFile.write("DMICRT, LE, MMIXDME, MMIXDMI, PE, PEEQ, PEMAG, S, SDEG, STATUS\n") 
    finalFile.write("** HISTORY OUTPUT: H-Output-1 \n")
    finalFile.write("*Output, history, variable=PRESELECT, frequency=1 \n")
    finalFile.write("** \n")
    finalFile.write("*End Step \n")
    
    finalFile.close()
  
createINP()

    
    
    
    
    
         
    
        
