forAll(porousRegions, i)
{
    radiation::radiationModel& rad = radiationPorous[i];
    if(finalIter)
    {
        rad.correct();
    }
}

forAll(fluidRegions, i)
{
    rhoThermo& thermo = thermoFluid[i];
    radiation::radiationModel& rad = radiation[i];
    fv::options& fvOptions = fluidFvOptions[i];
    volScalarField& he = thermo.he();
    fvOptions.correct(he);
    thermo.correct();
    if(finalIter)
    {
        rad.correct();
    }
}

forAll(solidRegions, i)
{
    solidThermo& thermo = thermoSolid[i];
    fv::options& fvOptions = solidHeatSources[i];
    volScalarField& h = thermo.he();
    fvOptions.correct(h);
    thermo.correct();
}

