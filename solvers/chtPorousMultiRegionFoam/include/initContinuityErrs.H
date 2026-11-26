PtrList<uniformDimensionedScalarField> fluidCumulativeContErrIO(fluidRegions.size());
UPtrList<scalar> fluidCumulativeContErr(fluidCumulativeContErrIO.size());

forAll(fluidCumulativeContErrIO, i)
{
    const fvMesh& mesh = fluidRegions[i];

    fluidCumulativeContErrIO.set
    (
        i,
        new uniformDimensionedScalarField
        (
            IOobject
            (
                "fluidCumulativeContErr",
                runTime.timeName(),
                "uniform",
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            dimensionedScalar(dimless, Zero)
        )
    );
}

forAll(fluidCumulativeContErrIO, i)
{
    fluidCumulativeContErr.set(i, &fluidCumulativeContErrIO[i].value());
}
