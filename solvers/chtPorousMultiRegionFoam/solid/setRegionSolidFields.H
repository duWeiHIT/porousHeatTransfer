solidThermo& thermo = thermoSolid[i];

radiation::radiationModel& rad = radiationSolid[i];

const volScalarField& rho = thermo.rho();

tmp<volScalarField> tcp = thermo.Cp();
const volScalarField& Cp = tcp();

if (!thermo.isotropic())
{
    volSymmTensorField& aniAlpha = aniAlphaSolid[i];
    tmp<volVectorField> tKappaByCp = thermo.Kappa()/Cp;
    const coordinateSystem& coodSys = coordinateSolid[i];

    aniAlpha.primitiveFieldRef() =
        coodSys.transformPrincipal
        (
            mesh.cellCentres(),
            tKappaByCp()
        );

    aniAlpha.correctBoundaryConditions();
}

volScalarField& h = thermo.he();

fv::options& fvOptions = solidHeatSources[i];
