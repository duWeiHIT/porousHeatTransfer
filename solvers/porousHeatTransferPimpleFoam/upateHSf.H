
forAll(cZones, zonei)
{
    tmp<scalarField> thSfValue = hSfCoeff[zonei].value(runTime.timeOutputValue());
    const scalarField& hSfValue = thSfValue();
    forAll(cZones[zonei], i)
    {
        hSf[cZones[zonei][i]] = hSfValue[i];
    }
}
