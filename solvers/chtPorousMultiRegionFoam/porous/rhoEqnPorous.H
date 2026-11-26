{
    fvScalarMatrix rhoEqn
    (
        porosity*fvm::ddt(rho)
      + fvc::div(phi)
      ==
      fvOptions(rho)
    );

    fvOptions.constrain(rhoEqn);

    rhoEqn.solve();

    fvOptions.correct(rho);
}
