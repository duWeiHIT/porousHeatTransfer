{
    volScalarField& h = thermoS.he();

    tmp<volScalarField> tcp = thermoS.Cp();
    const volScalarField& Cp = tcp();
    const volScalarField rhoCp = thermoS.rho()*Cp;
    if (!thermoS.isotropic())
    {
        volSymmTensorField& aniKappa = aniKappaPorous[porousRegionI];
        tmp<volVectorField> tKappa = thermoS.Kappa();
        const coordinateSystem& coodSys = coordinatePorous[porousRegionI];

        aniKappa.primitiveFieldRef() =
            coodSys.transformPrincipal
            (
                mesh.cellCentres(),
                tKappa()
            );

        aniKappa.correctBoundaryConditions();
    }

    fv::options& fvOptionsPorous = porousFvOptions[porousRegionI];
    radiation::radiationModel& radPorous = radiationPorous[porousRegionI];

    tmp<scalarField> tmappedHSf = mapper.mapSrcToTgt(hSf.field());
    tmp<scalarField> tmappedTf = mapper.mapSrcToTgt(T.field());
    const scalarField& mappedHSf = tmappedHSf();
    const scalarField& mappedTf = tmappedTf();
    const labelListList& addrReverse = meshToMeshPorous[i].tgtToSrcCellAddr();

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

    fvScalarMatrix TsEqn
    (
        oneMinusPorosity*rhoCp*fvm::ddt(Ts)
        ==
        (
            thermoS.isotropic()
            ? fvm::laplacian(thermoS.kappa()*oneMinusPorosity, Ts, "laplacian(alpha,h)")
            : fvm::laplacian(aniKappaPorous[i]*oneMinusPorosity, Ts, "laplacian(alpha,h)")
        )
        + hSfTgt.v()*ASfTgt.v()*TfTgt.v()
        - fvm::Sp(hSfTgt.v()*ASfTgt.v(), Ts)
        + radPorous.ST(Ts)
        + fvOptionsPorous(rhoCp, Ts)
    );

    TsEqn.relax();

    fvOptionsPorous.constrain(TsEqn);


    Info<< "\nSolving for porous solid region:[ "<< psMesh.name()<<" ]"<<nl << endl;

    if (finalIter)
    {
        psMesh.data().setFinalIteration(true);
    }

    TsEqn.solve(Ts.select(finalIter));

    fvOptions.correct(Ts);

    h == thermoS.he(thermoS.p(), Ts);

    thermoS.correct();
        
    if(finalIter && !coupled && (iter == energyInnerIter - 1))  
    {
        radPorous.correct();

        const volScalarField* GPtr = psMesh.cfindObject<volScalarField>("G");
        if(GPtr)
        {
            volScalarField& G = GSolid[i];
            const scalarField& GField = GPtr->primitiveField();

            tmp<scalarField> tmappedG = mapper.mapTgtToSrc(GField);
            const scalarField& mappedG = tmappedG();
            const labelListList& addr = meshToMeshPorous[i].srcToTgtCellAddr();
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
