{
    volScalarField& he = thermo.he();

    tmp<volScalarField> tCpv = thermo.Cpv();
    const volScalarField& Cpv = tCpv();

    tmp<volScalarField> tcps = thermoS.Cp();
    const volScalarField& Cps = tcps();
    TsSrc == T;
    CpsSrc == Cpv;

    tmp<scalarField> tmappedTs = mapper.mapTgtToSrc(Ts.field());
    tmp<scalarField> tmappedCps = mapper.mapTgtToSrc(Cps.field());
    const scalarField& mappedTs = tmappedTs();
    const scalarField& mappedCps = tmappedCps();

    const labelListList& addr = mapper.srcToTgtCellAddr();

    forAll(TsSrc, celli)
    {
        if(addr[celli].size())
        {
            TsSrc[celli] = mappedTs[celli];
            CpsSrc[celli] = mappedCps[celli];
        }
    }

    TsSrc.correctBoundaryConditions();
    CpsSrc.correctBoundaryConditions();

    forAll(porousCoupledBoundary, patchi)
    {
        const wordPair& patchPair = porousCoupledBoundary[patchi];
        const word& srcPatchName = patchPair.first();
        const word& tgtPatchName = patchPair.second();
        const label srcPatchi = mesh.boundaryMesh().findPatchID(srcPatchName, false);
        const label tgtPatchi = psMesh.boundaryMesh().findPatchID(tgtPatchName, false);
        
        distributedWeightedFvPatchFieldMapper patchMapper
        (
            AMIs[patchi].singlePatchProc(),
            (
                AMIs[patchi].distributed()
                ? AMIs[patchi].hasTgtMap()  // pointer to map
                : nullptr
            ),
            AMIs[patchi].srcAddress(),
            AMIs[patchi].srcWeights()
        );

        const scalarField& Tsp = Ts.boundaryField()[tgtPatchi];

        scalarField& TsSrcp = TsSrc.boundaryFieldRef()[srcPatchi];

        scalarField mappedTsp(TsSrcp.size());

        mappedTsp.map(Tsp, patchMapper);

        if(mappedTsp.size() != TsSrcp.size())
        {
            FatalErrorInFunction
                << "mapped field size: " << mappedTsp.size()
                << " does not match field size: " << TsSrcp.size()
                << abort(FatalError);
        }

        TsSrcp = mappedTsp;
    }

    fvScalarMatrix EEqn
    (
        porosity*fvm::ddt(rho, he) + fvm::div(phi, he) //+ mvConvection->fvmDiv(phi, he)
        + porosity*fvc::ddt(rho, K) + fvc::div(phi, K)
      + (
            he.name() == "e"
          ? fvc::div
            (
                phi/fvc::interpolate(rho),
                p,
                "div(phi,p)"
            )
          : -dpdt
        )
     ==
      fvm::laplacian(turbulence.alphaEff()*porosity, he)
      + rad.Sh(thermo, he)
      + porosity*rho*(U&g)
      + hSf.v()*ASf.v()*(TsSrc.v() - T.v() + he.v()/Cpv.v())
      - fvm::Sp(hSf.v()*ASf.v()/Cpv.v(), he)
      + fvOptions(rho, he)
    );

    EEqn.relax();

    fvOptions.constrain(EEqn);

    if (coupled)
    {
        fvMatrixAssemblyPtr->addFvMatrix(EEqn);
    }
    else
    {
        EEqn.solve(he.select(finalIter));
        fvOptions.correct(he);

        thermo.correct();

        if(finalIter && (iter == energyInnerIter - 1))
        {
            rad.correct();
        }

        Info<< "Min/max T:" << min(T).value() << ' '
            << max(T).value() << endl;
    }
}
