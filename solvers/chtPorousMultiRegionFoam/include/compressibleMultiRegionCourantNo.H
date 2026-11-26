    scalar CoNum = -GREAT;

    forAll(fluidRegions, regioni)
    {
        const fvMesh& mesh = fluidRegions[regioni];

        CoNum = max
        (
            compressibleCourantNo
            (
                mesh,
                runTime,
                rhoFluid[regioni],
                phiFluid[regioni]
            ),
            CoNum
        );
    }

