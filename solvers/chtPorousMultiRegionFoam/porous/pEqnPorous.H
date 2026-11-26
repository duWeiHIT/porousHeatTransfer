bool closedVolume = p_rgh.needReference();
dimensionedScalar compressibility = fvc::domainIntegrate(psi);
bool compressible = (compressibility.value() > SMALL);

rho = thermo.rho();

// Thermodynamic density needs to be updated by psi*d(p) after the
// pressure solution
const volScalarField psip0(psi*p);

volScalarField rAU("rAU", 1.0/UEqn.A());
rhoPorous = rho;
if(!(porous.isDarcyVelocity()))
{
    rhoPorous *= porosity;
}
surfaceScalarField rhorAUf("rhorAUf", fvc::interpolate(rhoPorous*rAU));
volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p_rgh));

surfaceScalarField phig(-rhorAUf*ghf*fvc::snGrad(rho)*mesh.magSf());

surfaceScalarField phiHbyA
(
    "phiHbyA",
    fvc::flux(rhoPorous*HbyA) + phig
);

if(porous.isDarcyVelocity())
{
    phiHbyA += rhorAUf/fvc::interpolate(porosity)*fvc::ddtCorr(rhoPorous, U, phi);
}
else
{
    phiHbyA += rhorAUf*fvc::ddtCorr(rhoPorous, U, phi);
}

// Update the pressure BCs to ensure flux consistency
constrainPressure(p_rgh, rhoPorous, U, phiHbyA, rhorAUf);

{
    fvScalarMatrix p_rghDDtEqn
    (
        porosity*(fvc::ddt(rho) + psi*correction(fvm::ddt(p_rgh)))
      + fvc::div(phiHbyA)
      ==
      fvOptions(psi, p_rgh, rho.name())
    );

    for (int nonOrth=0; nonOrth<=nNonOrthCorr; nonOrth++)
    {
        fvScalarMatrix p_rghEqn
        (
            p_rghDDtEqn
          - fvm::laplacian(rhorAUf, p_rgh)
        );

        p_rghEqn.setReference
        (
            pRefCell,
            compressible ?  getRefCellValue(p_rgh, pRefCell) : pRefValue
        );

        p_rghEqn.solve
        (
            p_rgh.select
            (
                (
                    oCorr == nOuterCorr-1
                 && corr == nCorr-1
                 && nonOrth == nNonOrthCorr
                )
            )
        );

        if (nonOrth == nNonOrthCorr)
        {
            phi = phiHbyA + p_rghEqn.flux();

            p_rgh.relax();

            U = HbyA
              + rAU*fvc::reconstruct((phig + p_rghEqn.flux())/rhorAUf);
            U.correctBoundaryConditions();

            Info<<"maxMag(U): "<<gMax(mag(U.field()))<<" minMag(U): "<<gMin(mag(U.field()))<<endl;
            fvOptions.correct(U);
            K = 0.5*magSqr(U);
        }
    }

    p = p_rgh + rho*gh;
}

pressureControl.limit(p);

// For closed-volume cases adjust the pressure and density levels
// to obey overall mass continuity
if (closedVolume)
{
    if (!compressible)
    {
        p += dimensionedScalar
        (
            "p",
            p.dimensions(),
            pRefValue - getRefCellValue(p, pRefCell)
        );
    }
    else
    {
        p += (initialMass - fvc::domainIntegrate(psi*p))
            /compressibility;
        thermo.correctRho(psi*p - psip0, rhoMin, rhoMax);
        rho = thermo.rho();
        p_rgh = p - rho*gh;
        p_rgh.correctBoundaryConditions();
    }
}
else
{
   thermo.correctRho(psi*p - psip0, rhoMin, rhoMax);
}

#include "rhoEqnPorous.H"
#include "fluidContinuityErrors.H"

rho = thermo.rho();

if (thermo.dpdt())
{
    dpdt = fvc::ddt(p)*porosity;
}
