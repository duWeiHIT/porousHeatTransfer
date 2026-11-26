{
    volScalarField& h = thermoS.he();

    tmp<volScalarField> tcp = thermoS.Cp();
    const volScalarField& Cp = tcp();
    const volScalarField& rho = thermoS.rho();
    if (!thermoS.isotropic())
    {
        volSymmTensorField& aniAlpha = aniAlphaPorous[porousRegionI];
        tmp<volVectorField> tKappaByCp = thermoS.Kappa()/Cp;
        const coordinateSystem& coodSys = coordinatePorous[porousRegionI];

        aniAlpha.primitiveFieldRef() =
            coodSys.transformPrincipal
            (
                psMesh.cellCentres(),
                tKappaByCp()
            );

        aniAlpha.correctBoundaryConditions();
    }

    fv::options& fvOptionsPorous = porousFvOptions[porousRegionI];
    radiation::radiationModel& radPorous = radiationPorous[porousRegionI];

    tmp<scalarField> tmappedHSf = mapper.mapSrcToTgt(hSf.field());
    tmp<scalarField> tmappedTf = mapper.mapSrcToTgt(T.field());
    const scalarField& mappedHSf = tmappedHSf();
    const scalarField& mappedTf = tmappedTf();
    const labelListList& addrReverse = mapper.tgtToSrcCellAddr();

    forAll(hSfTgt, celli)
    {
        if(addrReverse[celli].size())
        {
            hSfTgt[celli] = mappedHSf[celli];
            TfTgt[celli] = mappedTf[celli];
        }
    }
    hSfTgt.correctBoundaryConditions();
    TfTgt.correctBoundaryConditions();

    dimensionedScalar one(dimless, 1.0);

    volScalarField oneMinusPorosity = one - porosityPorous[porousRegionI];

    fvScalarMatrix hEqn
    (
        oneMinusPorosity*fvm::ddt(rho, h)
        ==
        (
            thermoS.isotropic()
            ? fvm::laplacian(thermoS.alpha()*oneMinusPorosity, h, "laplacian(alpha,h)")
            : fvm::laplacian(aniAlphaPorous[i]*oneMinusPorosity, h, "laplacian(alpha,h)")
        )
        + hSfTgt.v()*ASfTgt.v()*(TfTgt.v() - Ts.v() + h.v()/Cp.v())
        - fvm::Sp(hSfTgt.v()*ASfTgt.v()/Cp.v(), h)
        + radPorous.Sh(thermoS, h)
        + fvOptionsPorous(rho, h)
    );

    hEqn.relax();

    fvOptionsPorous.constrain(hEqn);


    Info<< "\nSolving for porous solid region:[ "<< psMesh.name()<<" ]"<<nl << endl;

    if (finalIter)
    {
        psMesh.data().setFinalIteration(true);
    }

    hEqn.solve(h.select(finalIter));

    fvOptions.correct(h);

    thermoS.correct();
        
    if(finalIter && !coupled && (iter == energyInnerIter - 1))  
    {
        radPorous.correct();

        const volScalarField* GPtr = psMesh.cfindObject<volScalarField>("G");
        if(GPtr)
        {
            volScalarField& G = GSolid[i];
            G = 4.0*constant::physicoChemical::sigma*pow4(T);
            const scalarField& GField = GPtr->primitiveField();

            tmp<scalarField> tmappedG = mapper.mapTgtToSrc(GField);
            const scalarField& mappedG = tmappedG();
            const labelListList& addr = mapper.srcToTgtCellAddr();
            forAll(G, celli)
            {
                if(addr[celli].size())
                {
                    G[celli] = mappedG[celli];
                }
            }
        }
    }

    Info<< "Min/max Ts:" << min(Ts).value() << ' '
        << max(Ts).value() << endl;

    if (finalIter)
    {
        psMesh.data().setFinalIteration(false);
    }
}
