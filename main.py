# -*- coding: utf-8 -*-
"""
Spyder Editor

This is a temporary script file.
"""

from createMeshDCB import createParamMeshDCB
from createMeshSSY import createParamMeshSSY
import os
import shutil

# Entry-point script: guides the user through parameter input, mesh generation,
# Abaqus .inp creation, and job submission for either the SSY or DCB model.

print("This code allows to determine the failure mechanism taking place along a patterned interface with grooves \n")
print("You can use a small-scale yielding or a DCB model \n")
print("You will first be asked to enter the parameters \n")
print("Meshing and running simulations is then automatic \n")
print("WARNING: You need to install the Gmsh python API before (readme.txt) \n")
print("WARNING: for the DCB model, you need to use an ACADEMIC license of Abaqus \n")
print("\n \n")

def createPropertiesFile(material1,material2,material3,geometry,cohesive,cohesive2):
    #This functin create a file wihth all the dimensions and properties that 
    #can be red by Abaqus to write the inp
    # Writes all simulation parameters to PropertiesModel.txt in a fixed order
    # so that FromMeshToInp_SSY_global.py and FromMeshToInp_DCB.py can read them
    # using fixed line indices via numpy.genfromtxt.
    name = "PropertiesModel.txt"
    file = open(name,"w+")
    file.write(str(material1[0]) + "\n" + str(material1[1]) + "\n") #E nu
    file.write(str(material2[0]) + "\n " + str(material2[1]) + "\n")
    file.write(str(material3[0]) + "\n " + str(material3[1]) + "\n")
    file.write(str(cohesive[0]) + "\n " + str(cohesive[1]) + "\n" + str(cohesive[2]) + "\n") #Gi Gii SCi
    file.write(str(cohesive2[0]) + "\n " + str(cohesive2[1]) + "\n" + str(cohesive2[2]) + "\n")
    file.write(str(geometry[0]) + "\n " + str(geometry[1])+ "\n" + str(geometry[2]) + "\n")
    file.write(str(geometry[3]) + "\n " + str(geometry[4]) + "\n" + str(geometry[5]) + "\n")
    file.write(str(jobnummer))
    file.close()
    
print("Select the model you want to use \n")
modelType = input("SSY (1) or DCB (2):")
modelType = int(modelType)

#If SSY model is run
if modelType == 1:
    #encoding the parameters
    print("*** You are running the SSY model \n")
    print("* Enter the material properties and SSY geometry parameters \n")
    # Material properties -- values entered in GPa and converted to MPa internally
    Etop = float(input("Young's modulus of the upper part (filling grooves) [GPa]:"))
    Etop = Etop * 1000  # convert GPa to MPa
    nutop = float(input("Poisson ratio of the upper part (filling grooves) [-]:"))
    Ebot = float(input("Young's modulus of the lower part (grooves) [GPa]:"))
    Ebot = Ebot * 1000
    nubot = float(input("Poisson ratio of the lower part (grooves) [-]:"))
    print("* Enter the groove dimensions \n")
    D = float(input("Groove depth [mm]: "))
    L = float(input("Groove length [mm]: "))
    S = float(input("Groove spacing [mm]: "))
    print("Enter the cohesive properties of the interface \n")
    Gint = float(input("Cohesive energy of the interface [J/m²]: "))
    Gint = Gint/1000    # convert J/m² to mJ/mm²
    scint = float(input("Cohesive strength of the interface [MPa]: "))
    print("Enter the cohesive properties of the material fillingthe grooves \n")
    Gmat = float(input("Cohesive energy of the filling material [J/m²]: "))
    Gmat = Gmat/1000    # convert J/m² to mJ/mm²
    scmat = float(input("Cohesive strength of the filling material [MPa]: "))
    print("Enter the identifiation number of you simulation \n")
    jobnummer = int(input("Simulation identification number: "))
    geometricParam = [D,L,S]
    # Use the lower modulus as the reference for the interface characteristic length
    lowE = min(Etop,Ebot)
    cohesiveInt = [lowE,scint,Gint]     # [E_ref, sigma_c, Gc] for interface
    cohesiveCoh = [Etop,scmat,Gmat]     # [E, sigma_c, Gc] for bulk cohesive (groove filler)
    lcoh=0.001  # minimum cohesive element length [mm]
    
    #mesh is created usin Gmsh
    print("STEP 1: creating the mesh using Gmsh \n")
    createParamMeshSSY(cohesiveInt,cohesiveCoh, geometricParam, lcoh,jobnummer)
    print("Mesh created\n")
    
    #inp is created
    print("STEP 2: creating the Abaqus input file")
    print("Warning: A global mode I is applied to the model")
    material1 = [Ebot,nubot]
    material2 = [Etop,nutop]
    material3 = [0,0]           # no polymer interlayer for SSY model
    fullGeometry = [0,0,0,D,S,L]   # [hbot, htop, hp, D, S, W] -- thicknesses are not used in SSY
    cohesive = [Gint,Gint,scint]    # interface: GI=GII, scI used for both modes
    cohesive2 = [Gmat,Gmat,scmat]   # bulk: GI=GII, scI used for both modes
    createPropertiesFile(material1,material2,material3,fullGeometry,cohesive,cohesive2)
    # Copy the GMSH output to the generic name expected by FromMeshToInp_SSY_global.py
    inpBasic = "actualINPUT" + str(int(jobnummer)) + ".inp"
    shutil.copyfile(inpBasic,"actualINPUT.inp")
    # Run the Abaqus CAE script to build the final .inp (must be run inside Abaqus CAE environment)
    os.system('abaqus cae noGUI=FromMeshToInp_SSY_global.py')
    os.remove("actualINPUT.inp")    # clean up the temporary copy
    os.remove(inpBasic)             # clean up the GMSH-generated file
    print("Input has been created \n")
    
    #launching the simulation
    print("STEP 3: Launching the job \n")
    # Build the job name encoding all key parameters for easy identification
    modelName = "SSY_Etop-"+ str(int(Etop/1000)) + "_Ebot_" + str(int(Ebot/1000)) 
    modelName += "_D_" + str(int(1000*D)) + "_L_" + str(int(1000*L))
    modelName += "_S_" + str(int(1000*S)) + "_Grat_" + str(int(100*Gmat/Gint))
    modelName += "_scrat_" + str(int(100*scmat/scint))
    commandLine='abaqus job=' + modelName + " input=" + modelName + ".inp interactive"
    os.system(commandLine)
    print("Job finished \n")
    print("You can now open the ODB file \n")
    
elif modelType == 2:
    #encoding properties and dimensions
    print("*** You are running the DCB model \n")
    print("* Enter the material properties and DCB geometry parameters \n")
    # Material properties -- values entered in GPa and converted to MPa internally
    Etop = float(input("Young's modulus of the upper adherend (no grooves) [GPa]:"))
    Etop = Etop * 1000
    nutop = float(input("Poisson ratio of the upper adherend (no grooves) [-]:"))
    Ebot = float(input("Young's modulus of the lower adherend (grooves) [GPa]:"))
    Ebot = Ebot * 1000
    nubot = float(input("Poisson ratio of the lower adherend (grooves) [-]:"))
    hbot = float(input("Thickness of the lower adherend (grooves) [mm]:"))
    Elayer = float(input("Young's modulus of the interlayer material feeling the grooves [GPa]:"))
    Elayer = Elayer * 1000
    nulayer = float(input("Poisson ratio of the interlayer material feeling the grooves [-]:"))
    hlayer = float(input("Thickness of the interlayer [mm]:"))
    print("* Enter the groove dimensions \n")
    D = float(input("Groove depth [mm]: "))
    L = float(input("Groove length [mm]: "))
    S = float(input("Groove spacing [mm]: "))
    print("Enter the cohesive properties of the interface \n")
    Gint = float(input("Cohesive energy of the interface [J/m²]: "))
    Gint = Gint/1000    # convert J/m² to mJ/mm²
    scint = float(input("Cohesive strength of the interface [MPa]: "))
    print("Enter the cohesive properties of the material fillingthe grooves \n")
    Gmat = float(input("Cohesive energy of the filling material [J/m²]: "))
    Gmat = Gmat/1000    # convert J/m² to mJ/mm²
    scmat = float(input("Cohesive strength of the filling material [MPa]: "))
    print("Enter the identifiation number of you simulation \n")
    jobnummer = int(input("Simulation identification number: "))
    geometricParam = [D, L, S]
    cohesive_int = [scint,Gint]     # [sigma_c, Gc] for the interface
    cohesive_coh = [scmat,Gmat]     # [sigma_c, Gc] for the bulk cohesive material
    bottomAdherend = [Ebot, hbot]
    # Top adherend thickness is computed to match beam stiffness (EI matching for symmetric DCB)
    htop = hbot*(Ebot/Etop)**0.5
    topAdherend = [Etop, htop]
    interlayer = [Elayer, hlayer]
    lcoh = 0.001    # minimum cohesive element length [mm]
    
    #creating the mesh
    print("STEP 1: creating the mesh using Gmsh \n")
    createParamMeshDCB(bottomAdherend, topAdherend, cohesive_int,cohesive_coh, geometricParam,interlayer, lcoh,jobnummer)
    print("Mesh created\n")
    
    #creatin the inp file
    print("STEP 2: creating the Abaqus input file")
    material1 = [Ebot,nubot]
    material2 = [Etop,nutop]
    material3 = [Elayer,nulayer]
    fullGeometry = [hbot,htop,hlayer,D,S,L]
    cohesive = [Gint,Gint,scint]    # interface: GI=GII
    cohesive2 = [Gmat,Gmat,scmat]   # bulk: GI=GII
    createPropertiesFile(material1,material2,material3,fullGeometry,cohesive,cohesive2)
    # Copy the GMSH output to the generic name expected by FromMeshToInp_DCB.py
    inpBasic = "actualINPUT" + str(int(jobnummer)) + ".inp"
    shutil.copyfile(inpBasic,"actualINPUT.inp")
    # Run the Abaqus CAE script to build the final .inp
    os.system('abaqus cae noGUI=FromMeshToInp_DCB.py')
    os.remove("actualINPUT.inp")    # clean up the temporary copy
    os.remove(inpBasic)             # clean up the GMSH-generated file
    print("Input has been created \n")
    
    #launching the simulaton
    print("STEP 3: Launching the job \n")    
    # Build the job name encoding all key parameters
    modelName = "DCB_hbot-"+ str(int(hbot)) + "_Ebot_" + str(int(Ebot/1000)) 
    modelName += "_hlayer_" + str(int(1000*hlayer)) +"_Elayer_" + str(int(Elayer/1000))
    modelName += "_D_" + str(int(1000*D)) + "_L" + str(int(1000*L))
    modelName += "_S_" + str(int(1000*S)) + "_Grat_" + str(int(100*(Gmat/Gint)))
    modelName += "_scrat_" + str(int(100*(scmat/scint)))
    
    commandLine='abaqus job=' + modelName + " input=" + modelName + ".inp interactive"
    os.system(commandLine)
    print("Job finished \n")
    print("You can now open the ODB file \n")
    
else:
    "You did not select a model. Relaunch the code and insert 1 to use the small-scale yielding model (SSY) and 2 to use the DCB model"
