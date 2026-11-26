IOobject dpdtHeader
(
    "dpdt",
    runTime.timeName(),
    mesh,
    IOobject::NO_READ,
    IOobject::NO_WRITE
);


Info<< "Creating field dpdt\n" << endl;

volScalarField dpdt
(
    dpdtHeader, 
    fvc::ddt(p)*porosity
);

if (!thermo.dpdt())
{
    dpdt == dimensionedScalar(dpdt.dimensions(), Zero);
    dpdt.writeOpt(IOobject::NO_WRITE);
}
