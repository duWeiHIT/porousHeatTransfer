{
    volScalarField& he = thermo.he();

    tmp<volScalarField> tCpv = thermo.Cpv();

    fvScalarMatrix EEqn
    (
        porosity*fvm::ddt(rho, he) + fvm::div(phi, he)
      + porosity*fvc::ddt(rho, K) + fvc::div(phi, K)
      + (
            he.name() == "e"
          ? fvc::div
            (
                phi/fvc::interpolate(rho),
                p,
                "div(phi,p)"
            )
          : -dpdt
        )
     ==
      fvm::laplacian(turbulence->alphaEff()*porosity, he)
      + porosity*rho*(U&g)
      - fvm::Sp(hsf.v()*Asf.v()/tCpv.cref().v(), he)
      + hsf.v()*Asf.v()*(he.v()/tCpv.cref().v() + Ts.v() - T.v())
      + fvOptions(rho, he)
    );

    EEqn.relax();

    fvOptions.constrain(EEqn);

    EEqn.solve();

    fvOptions.correct(he);

    thermo.correct();

    Info<< "T fluid min/max   = " << min(T).value() << ", "
        << max(T).value() << endl;
    
    tCpv.clear();
}

