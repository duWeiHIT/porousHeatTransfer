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
    porousHeatTransferPimpleFoam

Group
    

Description
    Transient solver for compressible, turbulent flow with in porous medium.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"                              /*OpenFOAM有限体积法头文件，此头文件包含有限体积法的离散，边界处理以及方程组求解*/
#include "turbulentFluidThermoModel.H"          /*湍流模型头文件，考虑湍流对动量和热量的影响时需要包含此文件*/
#include "radiationModel.H"                     /*辐射模型头文件*/
#include "solidThermo.H"                        /*固体物性模型头文件*/
#include "fvOptions.H"                          /*控制方程添加额外项头文件*/ 
#include "coordinateSystem.H"                   /*坐标系转换头文件*/
#include "localEulerDdtScheme.H"                /*局部Euler时间离散（LTS）格式 */
#include "IOporosityModelList.H"                /*多孔介质阻力模型头文件*/
#include "fvcSmooth.H"                          /* 显式场平滑工具*/
#include "loopControl.H"                        /*每个时间步上，内循环迭代控制头文件*/
#include "pimpleControl.H"                      /*压力-速度耦合循环迭代控制头文件*/ 
#include "pressureControl.H"                    /*压力数值限制头文件*/ 
#include "CorrectPhi.H"                         /*进出口边界动量守恒修正文件*/
#include "porousHeatTransferModels.H"           /*多孔介质容积换热模型头文件*/

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient solver for buoyant, turbulent fluid flow and solid heat"
        " conduction with conjugate heat transfer"
        " between solid and fluid regions, including"
        " reacting, multiphase particle clouds"
    );

    /*运行时后处理头文件，处理 -postProcess 等命令行模式，使同一可执行程序也能只执行后处理功能*/ 
    #include "postProcess.H"

    #include "addCheckCaseOptions.H"            /*OpenFOAM运行案例模式控制，单步执行（调试时使用）*/ 
    #include "setRootCaseLists.H"               /*从控制台窗口读取当前案例所在的绝对路径，并行时初始化OpenMPI*/ 
    #include "createTime.H"                     /*创建时间对象 runTime*/ 
    #include "createMesh.H"                      /*从文件中读取网格数据并创建网格对象*/ 
    #include "createControl.H"                  /*创建速度-压力耦合求解控制*/ 
    #include "createTimeControls.H"             /*时间步控制，基于流体域速度控制*/ 
    #include "initContinuityErrs.H"             /*初始化连续性方程残差*/ 
    #include "createFields.H"                   /*创建物理量场*/ 

    #include "createFieldRefs.H"                /*创建物理量场的引用*/ 

    turbulence->validate();

    if (!LTS)
    {
        #include "compressibleCourantNo.H"
        #include "setInitialDeltaT.H"
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        /*读取流体域上最大库朗数和时间步长限制*/
        #include "readTimeControls.H"

        // 时间步稳定性控制
        // LTS开启时构造局部倒数时间步；否则用流体Courant数、界面Courant数
        // 和固体傅里叶数共同限制全局时间步长
        if (LTS)
        {
            #include "setRDeltaT.H"
        }
        else
        {
            #include "compressibleCourantNo.H"
            #include "setDeltaT.H"
        }

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;
        /*求解连续性方程*/
        if (pimple.nCorrPIMPLE() <= 1)
        {
            #include "rhoEqn.H"
        }

        // --- PIMPLE loop
        while (pimple.loop())
        {
            /*求解动量预测方程*/
            #include "UEqn.H"
            
            // 压力校正循环
            // 可包含多次压力校正和非正交校正；每次都会修正phi、U、p_rgh和密度。
            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            // 求解固体能量方程
            #include "TsEqn.H"
            // 求解流体能量方程
            #include "EEqn.H"

            // 求解湍流方程
            if (pimple.turbCorr())
            {
                turbulence->correct();
            }

            Info<<nl;
        }

        rho = thermo.rho();

        // update heat transfer coefficient
        heatTransfer.update();

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
