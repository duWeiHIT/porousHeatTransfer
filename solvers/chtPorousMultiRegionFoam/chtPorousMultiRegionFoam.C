/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2020 OpenFOAM Foundation
    Copyright (C) 2018-2020 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    multiRegionPorousThermalParcelFoam

Group
    

Description
    Transient solver for multi-region buoyant, turbulent flow, solid heat conduction
    with conjugate heat transfer between fluid and solid regions and porous
    heat transfer with reacting, multiphase particle clouds.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"                                  /*OpenFOAM有限体积法头文件，此头文件包含有限体积法的离散，边界处理以及方程组求解*/
#include "turbulentFluidThermoModel.H"               /*湍流模型头文件，考虑湍流对动量和热量的影响时需要包含此文件*/
#include "radiationModel.H"                         /*辐射模型头文件*/
#include "rhoReactionThermo.H"                      /*流体物性模型头文件*/
#include "solidThermo.H"                            /*固体物性模型头文件*/
#include "regionProperties.H"                       /*多区域模型头文件，支持通过计算域名称识别具体的计算域*/
#include "coordinateSystem.H"                       /*坐标系转换头文件*/
#include "IOporosityModelList.H"                    /*多孔介质阻力模型头文件*/
#include "fluidRegionCourantNo.H"                   /*流体域库朗数计算头文件*/
#include "solidRegionDiffNo.H"                      /*固体域傅里叶数计算头文件*/
#include "fvcSmooth.H"                              /*显式场平滑工具*/
#include "loopControl.H"                            /*每个时间步上，内循环迭代控制头文件*/
#include "pimpleControl.H"                          /*压力-速度耦合循环迭代控制头文件*/
#include "pressureControl.H"                        /*压力数值限制头文件*/ 
#include "CorrectPhi.H"                             /*进出口边界动量守恒修正文件*/
#include "fvOptions.H"                              /*控制方程添加额外项头文件*/ 
#include "porousHeatTransferModels.H"               /*多孔介质容积换热模型头文件*/
#include "meshToMesh.H"                             /*基于网格映射数据传递方法头文件*/
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient solver for multi-region compressible, turbulent fluid flow,"
        " solid heat conduction with conjugate heat transfer"
        " between solid and fluid regions, and porous heat transfer,"
        " including reacting, multiphase particle clouds"
    );

    /*运行时后处理头文件，处理 -postProcess 等命令行模式，使同一可执行程序也能只执行后处理功能*/ 
    #define NO_CONTROL
    #define CREATE_MESH createMeshesPostProcess.H
    #include "postProcess.H"

    #include "addCheckCaseOptions.H"                     /*OpenFOAM运行案例模式控制，单步执行（调试时使用）*/ 
    #include "setRootCaseLists.H"                        /*从控制台窗口读取当前案例所在的绝对路径，并行时初始化OpenMPI*/ 
    #include "createTime.H"                             /*创建时间对象 runTime*/
    #include "createMeshes.H"                           /*从文件中读取网格数据并创建网格对象*/ 
    #include "createFields.H"                           /*创建各区域物理量场*/ 
    #include "initContinuityErrs.H"                     /*初始化连续性方程残差*/
    #include "createTimeControls.H"                     /*时间步控制，基于流体域速度控制*/
    #include "createSolidTimeControls.H"                /*时间步控制，基于固体域上热扩散的傅里叶数控制*/
    #include "compressibleMultiRegionCourantNo.H"       /*计算流体域上的库朗数*/
    #include "solidRegionDiffusionNo.H"                 /*计算固体域导热的傅里叶数*/
    #include "setInitialMultiRegionDeltaT.H"            /*设置初始时间步长*/ 

    #include "createCoupledRegions.H"                   /*创建热耦合区域*/

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"                       /*读取流体域上最大库朗数*/
        #include "readSolidTimeControls.H"                  /*读取固体域上最大傅里叶数*/ 
        #include "createPIMPLEControls.H"                   /*创建多区域的压力-速度耦合迭代参数*/ 

        #include "compressibleMultiRegionCourantNo.H"       /*计算流体域上的库朗数*/  
        #include "solidRegionDiffusionNo.H"                 /*计算固体域上的傅里叶数*/
        #include "setMultiRegionDeltaT.H"           /*基于库朗数和傅里叶数控制参数，计算允许的时间步长，仅在adjustTimeStep设置为true时*/

        ++runTime;                      /*推进时间步*/ 

        Info<< "Time = " << runTime.timeName() << nl << endl;

        
        if (nOuterCorr != 1)
        {
            forAll(fluidRegions, i)
            {
                #include "storeOldFluidFields.H"         /*存储上一迭代步的流场数据*/ 
            }
        }

        // --- PIMPLE loop
        for (int oCorr=0; oCorr<nOuterCorr; ++oCorr)
        {
            Info<<"PIMPLE iteration: "<<oCorr + 1<<nl<<endl;

            const bool finalIter = (oCorr == nOuterCorr-1);
            /*流体域上控制方程求解*/ 
            forAll(fluidRegions, i)
            {
                fvMesh& mesh = fluidRegions[i];
                /*读取压力-速度耦合迭代控制参数*/ 
                #include "readFluidMultiRegionPIMPLEControls.H"
                /*获取流体域上物理量*/
                #include "setRegionFluidFields.H"
                /*如果该流体域包含多孔介质，则启用多孔域流体求解流程*/ 
                if(porousModels[i].active())
                {
                    /*寻找多孔流体域对应的多孔固体域编号*/ 
                    const meshToMesh& mapper = meshToMeshPorous[i];
                    label porousRegionI = 0;
                    forAll(porousRegions, j)
                    {
                        if (porousRegions[j].name()
                            == mapper.tgtRegion().name())
                        {
                            porousRegionI = j;
                            break;
                        }
                    }
                    /*获得多孔固体域网格*/ 
                    fvMesh& psMesh = porousRegions[porousRegionI];
                    /*获取多孔固体域上物理量*/ 
                    #include "setRegionPorousFields.H"
                    /*求解多孔流体域、多孔固体域控制方程*/ 
                    #include "solvePorous.H"
                }
                else
                {
                    /*求解流体域控制方程*/
                    #include "solveFluid.H"
                }
            }
            /*固体域上控制方程求解*/
            forAll(solidRegions, i)
            {
                /*获取固体域网格*/ 
                fvMesh& mesh = solidRegions[i];
                /*读取固体域导热傅里叶数控制*/ 
                #include "readSolidMultiRegionPIMPLEControls.H"
                /*获取固体域物理量*/ 
                #include "setRegionSolidFields.H"
                /*求解固体域导热与辐射*/ 
                #include "solveSolid.H"
            }

            /*多区域热耦合求解，将多个计算域的能量方程组装到一个大矩阵中一次性完成求解
             该项耦合求解策略需要配合对应的边界条件使用，当包含多孔介质时不可用。启用该方法时，各区域能量方程不会单独求解*/ 
            if (coupled)
            {
                Info<< "\nSolving energy coupled regions " << endl;
                /*耦合求解多区域能量方程*/
                fvMatrixAssemblyPtr->solve();
                /*更新各区域物性参数*/ 
                #include "correctThermos.H"
                /*考虑到温度变化，修正浮力的影响*/ 
                forAll(fluidRegions, i)
                {
                    fvMesh& mesh = fluidRegions[i];
                    
                    /*读取库朗数*/ 
                    #include "readFluidMultiRegionPIMPLEControls.H"
                    /*获取流体域上的流场变量*/ 
                    #include "setRegionFluidFlowFields.H"

                    if (!frozenFlow)
                    {
                        Info<< "\nSolving for fluid region:[ "
                            << mesh.name()<< " ]" << endl;

                        if(porousModels[i].active())
                        {
                            IOporosityModelList&  porous = porousModels[i];
                            const volScalarField& porosity = porous.porosity();
                            // --- PISO loop
                            for(int corr=0; corr<nCorr; corr++)
                            {
                                /*求解多孔域压力方程，更新速度场*/ 
                                #include "pEqnPorous.H"
                            }
                        }
                        else
                        {
                            // --- PISO loop
                            for (int corr=0; corr<nCorr; corr++)
                            {
                                /*求解流体域压力方程，更新速度场*/
                                #include "pEqn.H"
                            }
                        }
                        /*求解湍流控制方程*/
                        turbulence.correct();
                    }

                    rho = thermo.rho();
                    Info<<"region: "<<mesh.name()<< " Min/max T:" 
                    << min(thermo.T()).value() << ' '
                    << max(thermo.T()).value() << endl;
                }
                /*清除本次组装的能量方程*/
                fvMatrixAssemblyPtr->clear();
            }

            /*多区域能量方程非全耦合求解时的内迭代耦合求解*/ 
            // Additional loops for energy solution only
            if (!coupled && !oCorr && nOuterCorr > 1)
            {
                loopControl looping(runTime, pimple, "energyCoupling");

                while (looping.loop())
                {
                    Info<< nl << looping << nl;

                    forAll(fluidRegions, i)
                    {
                        fvMesh& mesh = fluidRegions[i];

                        #include "readFluidMultiRegionPIMPLEControls.H"
                        #include "setRegionFluidFields.H"
                        frozenFlow = true;
                        
                        if(porousModels[i].active())
                        {
                            const meshToMesh& mapper = meshToMeshPorous[i];
                            label porousRegionI = 0;
                            forAll(porousRegions, j)
                            {
                                if (porousRegions[j].name()
                                    == mapper.tgtRegion().name())
                                {
                                    porousRegionI = j;
                                    break;
                                }
                            }
                            fvMesh& psMesh = porousRegions[porousRegionI];
                            #include "setRegionPorousFields.H"
                            /*基于已知的流场，求解多孔流体域能量方程与多孔固体域能量方程*/
                            #include "solvePorous.H"
                        }
                        else
                        {
                            /*基于已知的流场，求解流体域能量方程*/
                            #include "solveFluid.H"
                        }
                    }
                    /*求解固体域能量方程*/ 
                    forAll(solidRegions, i)
                    {
                        fvMesh& mesh = solidRegions[i];

                        #include "readSolidMultiRegionPIMPLEControls.H"
                        #include "setRegionSolidFields.H"
                        #include "solveSolid.H"
                    }
                }
            }
        }
        /*按照写出控制，写出特定时刻的物理量场数据*/
        runTime.write();

        /*打印求解耗时*/ 
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
