{
    volScalarField& h = sThermo.he();

    dimensionedScalar one ("one", dimless, 1.0);
    volScalarField oneMinusPorosity = one - porosity;
    volScalarField rhoCp = rhos*sThermo.Cp();

    fvScalarMatrix TsEqn
    (
        oneMinusPorosity*rhoCp*fvm::ddt(Ts)
      - (
           sThermo.isotropic()
         ? fvm::laplacian((sThermo.kappa()*oneMinusPorosity), Ts, "laplacian(alpha,h)")
         : fvm::laplacian(tKappa()*oneMinusPorosity, Ts, "laplacian(alpha,h)")
        )
      ==
        radiation->ST(Ts)
        + hsf.v()*Asf.v()*T.v()
        - fvm::Sp(hsf.v()*Asf.v(), Ts)
        + fvOptions(rhoCp, Ts)
    );

    TsEqn.relax();

    fvOptions.constrain(TsEqn);

    TsEqn.solve();   //mesh.solver(h.select(finalIter)));

    fvOptions.correct(Ts);

    h = sThermo.he(p, Ts);

    sThermo.correct();

    Info<< "Min/max T solid:" << min(Ts).value() << ' '
        << max(Ts).value() << endl;

    radiation->correct();
}
