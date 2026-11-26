

    IOporosityModelList&  porous = porousModels[i];
    const volScalarField& porosity = porous.porosity();

    const PtrList<AMIInterpolation>& AMIs = regionPatchAMIs[i];

    porousHeatTransferModels& heatTransfer = heatTransferModels[i];
    const volScalarField& ASf = heatTransfer.Asf();
    const volScalarField& hSf = heatTransfer.hsf();

    surfaceScalarField& phiByPorosity = phiByPorosityPorous[i];
    
    solidThermo& thermoS = thermoSolidPorous[porousRegionI];

    const volScalarField& ASfTgt = ASfPorous[porousRegionI];
    volScalarField& hSfTgt = hSfPorous[porousRegionI];
    
    // const volScalarField& Ts = TSolidPorous[porousRegionI];
    const volScalarField& Ts = thermoS.T();
    const volScalarField& T = thermo.T();

    volScalarField& TfTgt = TFluidPorous[porousRegionI];
    volScalarField& TsSrc = TSolid[i];
    volScalarField& CpsSrc = CpSolid[i];

    
