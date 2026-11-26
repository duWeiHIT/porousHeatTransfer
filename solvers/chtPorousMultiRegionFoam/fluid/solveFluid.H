if (finalIter)
{
    mesh.data().setFinalIteration(true);
}

if (frozenFlow)
{
    #include "YEqn.H"
    #include "EEqn.H"
}
else
{
    if (oCorr == 0)
    {
        #include "rhoEqn.H"
    }

    #include "UEqn.H"

    if (!coupled)
    {
        Info<< "\nSolving for fluid region:[ " << fluidRegions[i].name()<<" ]"<<nl<<endl;

        // --- PISO loop
        for (int corr=0; corr<nCorr; corr++)
        {
            #include "pEqn.H"
        }
    }

    #include "YEqn.H"

    if(!isoThermal)
    {
        #include "EEqn.H"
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
