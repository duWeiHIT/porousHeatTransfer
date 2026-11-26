if (finalIter)
{
    mesh.data().setFinalIteration(true);
}

if (frozenFlow)
{
    #include "YEqnPorous.H"

    heatTransfer.update();
    
    if(!isoThermal)
    {
        for(int iter = 0; iter<energyInnerIter; iter++)
        {
            #include "hEqnSolidPorous.H"
            #include "EEqnFluidPorous.H"

            if(coupled)
            {   
                break;
            }
        }
    }
}
else
{
    if (oCorr == 0)
    {
        #include "rhoEqnPorous.H"
    }
    
    #include "UEqnPorous.H"
    if (!coupled)
    {
        Info<< "\nSolving for porous fluid region:[ " << fluidRegions[i].name()<<" ]"<<nl<< endl;

        // --- PISO loop
        for (int corr=0; corr<nCorr; corr++)
        {
            #include "pEqnPorous.H"
        }
    }

    #include "YEqnPorous.H"

    heatTransfer.update();

    if(porous.isDarcyVelocity())
    {
        tmp<surfaceInterpolationScheme<scalar>> tinterpolateScheme
        = surfaceInterpolationScheme<scalar>::New
        (
            mesh,
            phi,
            mesh.interpolationScheme("reconstruct(porosity)")
        );

        phiByPorosity = phi/tinterpolateScheme->interpolate(porosity);
    }

    if(!isoThermal)
    {
        for(int iter = 0; iter<energyInnerIter; iter++)
        {
            #include "hEqnSolidPorous.H"
            #include "EEqnFluidPorous.H"

            if(coupled)
            {
                break;
            }
        }
    }

    if(!coupled)
    {
        turbulence.correct();

        rho = thermo.rho();
    }
}

if (finalIter)
{
    mesh.data().setFinalIteration(false);
}
