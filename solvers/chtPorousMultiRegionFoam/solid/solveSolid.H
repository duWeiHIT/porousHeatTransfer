if(!isoThermal)
{
    fvScalarMatrix hEqn
    (
        fvm::ddt(rho, h)
        - (
            thermo.isotropic()
            ? fvm::laplacian(thermo.alpha(), h, "laplacian(alpha,h)")
            : fvm::laplacian(aniAlphaSolid[i], h, "laplacian(alpha,h)")
        )
        ==
        rad.Sh(thermo, h)
        + fvOptions(rho, h)
    );

    hEqn.relax();

    fvOptions.constrain(hEqn);

    if (coupled)
    {
        fvMatrixAssemblyPtr->addFvMatrix(hEqn);
    }
    else
    {
        Info<< "\nSolving for solid region:[ "<< solidRegions[i].name()<<" ]"<<nl << endl;

        if (finalIter)
        {
            mesh.data().setFinalIteration(true);
        }

        hEqn.solve(h.select(finalIter));

        fvOptions.correct(h);

        thermo.correct();

        Info<< "Min/max T:" << min(thermo.T()).value() << ' '
            << max(thermo.T()).value() << endl;

        if (finalIter)
        {
            mesh.data().setFinalIteration(false);
        }
    }
}
