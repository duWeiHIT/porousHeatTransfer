    // Solve the Momentum equation
    if(porous.isDarcyVelocity())
    {
      UEqn =
      (
          fvm::ddt(rho, U) + fvm::div(phiByPorosity, U, "div(phi,U)")
        + turbulence.divDevRhoReff(U)

      ==
          fvOptions(rho, U)
      );
    }
    else
    {
      UEqn =
      (
          porosity*fvm::ddt(rho, U) + fvm::div(phi, U, "div(phi,U)")
        + porosity*turbulence.divDevRhoReff(U)
      ==
          fvOptions(rho, U)
      );
    }

    UEqn *= (1.0/porosity);

    porous.addResistance(UEqn);

    UEqn.relax();

    fvOptions.constrain(UEqn);

    if (momentumPredictor)
    {
        solve
        (
            UEqn
          ==
            fvc::reconstruct
            (
                (
                  - ghf*fvc::snGrad(rho)
                  - fvc::snGrad(p_rgh)
                )*mesh.magSf()
            ),
            U.select(finalIter)
        );

        fvOptions.correct(U);
        K = 0.5*magSqr(U);
    }
