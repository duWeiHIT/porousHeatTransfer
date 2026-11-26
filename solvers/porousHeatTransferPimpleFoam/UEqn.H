
    if(pZones.isDarcyVelocity())
    {
      UEqn =
      (
          fvm::ddt(rho, U) + fvm::div(phiByPorosity, U, "div(phi,U)")
        + turbulence->divDevRhoReff(U)

      ==
          fvOptions(rho, U)
      );
    }
    else
    {
      UEqn =
      (
          porosity*fvm::ddt(rho, U) + fvm::div(phi, U, "div(phi,U)")
        + porosity*turbulence->divDevRhoReff(U)
      ==
          fvOptions(rho, U)
      );
    }

    UEqn *= (1.0/porosity);

    pZones.addResistance(UEqn);

    UEqn.relax();
    
    fvOptions.constrain(UEqn);

    if (pimple.momentumPredictor())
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
            )
        );

        fvOptions.correct(U);
        K = 0.5*magSqr(U);
    }
