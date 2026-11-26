bool coupled = false;

{
    fvSolution solutionDict(runTime);
    solutionDict.readIfPresent("coupledEnergyField", coupled);
}

autoPtr<fvMatrix<scalar>> fvMatrixAssemblyPtr;

forAll(fluidRegions, i)
{
    const rhoThermo& thermo = thermoFluid[i];
    const auto& bpsi = thermo.T().boundaryField();

    forAll(bpsi, patchI)
    {
        if (bpsi[patchI].useImplicit())
        {
            coupled = true;
            break;
        }
    }
}

if(!coupled)
{
    if(!coupled)
    {
        forAll(solidRegions, i)
        {
            solidThermo& thermo = thermoSolid[i];
            const auto& bpsi = thermo.T().boundaryField();

            forAll(bpsi, patchI)
            {
                if (bpsi[patchI].useImplicit())
                {
                    coupled = true;
                    break;
                }
            }
        }
    }
}


forAll(fluidRegions, i)
{
    const rhoThermo& thermo = thermoFluid[i];
    if (coupled)
    {
        Info<< "Create fvMatrixAssembly." << endl;
        fvMatrixAssemblyPtr.reset
        (
            new fvMatrix<scalar>
            (
                thermo.he(),
                dimEnergy/dimTime
            )
        );
        break;
    }
}

if (coupled && !fvMatrixAssemblyPtr)
{

    forAll(solidRegions, i)
    {
        solidThermo& thermo = thermoSolid[i];
        Info<< "Create fvMatrixAssembly." << endl;
        fvMatrixAssemblyPtr.reset
        (
            new fvMatrix<scalar>
            (
                thermo.he(),
                dimEnergy/dimTime
            )
        );
        break;
    }
}
