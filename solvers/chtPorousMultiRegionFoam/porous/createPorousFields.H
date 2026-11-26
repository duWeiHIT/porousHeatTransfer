// Initialise Porous field pointer lists

PtrList<IOporosityModelList> porousModels(fluidRegions.size());
PtrList<porousHeatTransferModels> heatTransferModels(fluidRegions.size());
PtrList<surfaceScalarField> phiByPorosityPorous(fluidRegions.size());
PtrList<volScalarField> TSolid(fluidRegions.size());
PtrList<volScalarField> rhoSolid(fluidRegions.size());
PtrList<volScalarField> CpSolid(fluidRegions.size());
PtrList<volScalarField> GSolid(fluidRegions.size());

PtrList<meshToMesh> meshToMeshPorous(fluidRegions.size());
PtrList<PtrList<AMIInterpolation>> regionPatchAMIs(fluidRegions.size());

PtrList<volScalarField> TFluidPorous(porousRegions.size());

PtrList<solidThermo> thermoSolidPorous(porousRegions.size());

PtrList<radiation::radiationModel> radiationPorous(porousRegions.size());

PtrList<fv::options> porousFvOptions(porousRegions.size());

PtrList<coordinateSystem> coordinatePorous(porousRegions.size());
PtrList<volSymmTensorField> aniAlphaPorous(porousRegions.size());

PtrList<volScalarField> porosityPorous(porousRegions.size());
PtrList<volScalarField> hSfPorous(porousRegions.size());
PtrList<volScalarField> ASfPorous(porousRegions.size());
List<wordPair> porousCoupledBoundary;

forAll(fluidRegions, i)
{
    porousModels.set
    (
        i,
        new IOporosityModelList(fluidRegions[i])
    );

    if(porousModels[i].active())
    {
        const word coupledPorousRegion =
            porousModels[i].dictionary::get<word>("coupledPorousRegion");

        porousModels[i].readEntry<List<wordPair>>("coupledBoundary", porousCoupledBoundary);

        word interpolationName = porousModels[i].getOrDefault<word>
        (
            "interpolationMethod",
            "cellVolumeWeight"
        );

        const meshToMesh::interpolationMethod method =
             meshToMesh::interpolationMethodNames_.get(interpolationName);
        
        const word AMIMethodName =
             meshToMesh::interpolationMethodAMI(method);

        heatTransferModels.set
        (
            i,
            new porousHeatTransferModels
            (
                fluidRegions[i], 
                porousModels[i], 
                porousModels[i].isDarcyVelocity()
            )
        );

        const volScalarField& porosity = porousModels[i].porosity();

        phiByPorosityPorous.set
        (
            i,
            new surfaceScalarField
            (
                "phiByPorosity",
                phiFluid[i]/fvc::interpolate(porosity)
            )
        );

        TSolid.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "T.solid",
                    runTime.timeName(),
                    fluidRegions[i],
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                thermoFluid[i].T(),
                fvPatchFieldBase::extrapolatedCalculatedType()
            )
        );
        rhoSolid.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "rho.solid",
                    runTime.timeName(),
                    fluidRegions[i],
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                thermoFluid[i].rho(),
                fvPatchFieldBase::extrapolatedCalculatedType()
            )
        );
        CpSolid.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "Cp.solid",
                    runTime.timeName(),
                    fluidRegions[i],
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                thermoFluid[i].Cp()(),
                fvPatchFieldBase::extrapolatedCalculatedType()
            )
        );
        GSolid.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "G.solid",
                    runTime.timeName(),
                    fluidRegions[i],
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                fluidRegions[i],
                dimensionedScalar("G", dimMass/pow3(dimTime), 0.0)
            )
        );

        forAll(porousRegions, j)
        {
            if(porousRegions[j].name() == coupledPorousRegion)
            {

                PtrList<AMIInterpolation> patchAMIs(porousCoupledBoundary.size());

                forAll(porousCoupledBoundary, patchi)
                {
                    patchAMIs.set
                    (
                        patchi,
                        AMIInterpolation::New
                        (
                            AMIMethodName
                        )
                    );
                    const word& srcPatchi = porousCoupledBoundary[patchi].first();
                    const word& tgtPatchi = porousCoupledBoundary[patchi].second();
                    const polyPatch& srcPP = fluidRegions[i].boundaryMesh()[srcPatchi];
                    const polyPatch& tgtPP = porousRegions[j].boundaryMesh()[tgtPatchi];

                    patchAMIs[patchi].calculate(srcPP, tgtPP);
                }

                regionPatchAMIs.emplace_set(i, std::move(patchAMIs));


                meshToMeshPorous.set
                (
                    i,
                    new meshToMesh
                    (
                        fluidRegions[i],
                        porousRegions[j],
                        method,
                        meshToMesh::procMapMethod::pmAABB,
                        false
                    )
                );
                break;
            }
        }

        if(!meshToMeshPorous.set(i))
        {
            FatalErrorInFunction
                << "Could not find porous region named "
                << coupledPorousRegion
                << exit(FatalError);
        }
    }
}

forAll(porousRegions, i) 
{
    Info<<"*** Constructing porous fields and thermophysical properties for region:[ "
    <<porousRegions[i].name()<<" ]"<<nl<<endl;

    Info<< "    Adding to thermoSolidPorous\n" << endl;
    thermoSolidPorous.set(i, solidThermo::New(porousRegions[i], "solid"));
    
    Info<< "    Adding to TFluidPorous \n" << endl;
    TFluidPorous.set
    (
        i,
        new  volScalarField
        (
            IOobject
            (
                "T",
                runTime.timeName(),
                porousRegions[i],
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            thermoSolidPorous[i].T(),
            fvPatchFieldBase::extrapolatedCalculatedType()
        )
    );

    Info<<"create radiation model \n "<<endl;
    radiationPorous.set
    (
        i,
        radiation::radiationModel::New(thermoSolidPorous[i].T())
    );

    const dictionary& pimpleDict =
        porousRegions[i].solutionDict().subDict("PIMPLE");

    Info<< "    Adding fvOptions\n" << endl;
    porousFvOptions.set
    (
        i,
        new fv::options(porousRegions[i])
    );

    if (!porousFvOptions[i].optionList::size())
    {
        Info << "In Region: "<<porousRegions[i].name()<<" No finite volume options present"<<nl<< endl;
    }

    if (!thermoSolidPorous[i].isotropic())
    {
        Info<< "   Adding coordinateSystems\n" << endl;
        coordinatePorous.set
        (
            i,
            coordinateSystem::New
            (
                porousRegions[i],
                thermoSolidPorous[i],
                coordinateSystem::typeName_()
            )
        );

        tmp<volVectorField> tKappaByCp = 
            thermoSolidPorous[i].Kappa()/thermoSolidPorous[i].Cp();

        aniAlphaPorous.set
        (
            i,
            new volSymmTensorField
            (
                IOobject
                (
                    "AniAlpha",
                    runTime.timeName(),
                    porousRegions[i],
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                porousRegions[i],
                dimensionedSymmTensor(tKappaByCp().dimensions(), Zero),
                fvPatchFieldBase::extrapolatedCalculatedType()
            )
        );

        aniAlphaPorous[i].primitiveFieldRef() =
            coordinatePorous[i].transformPrincipal
            (
                porousRegions[i].cellCentres(),
                tKappaByCp()
            );

        aniAlphaPorous[i].correctBoundaryConditions();
    }

    porosityPorous.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "porosity",
                runTime.timeName(),
                porousRegions[i],
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            porousRegions[i],
            dimensionedScalar("porosity", dimless, 0.0),
            fvPatchFieldBase::extrapolatedCalculatedType()
        )
    );

    hSfPorous.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "hSf",
                runTime.timeName(),
                porousRegions[i],
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            porousRegions[i],
            dimensionedScalar("hSf", dimPower/dimArea/dimTemperature, 0.0),
            fvPatchFieldBase::extrapolatedCalculatedType()
        )
    );

    ASfPorous.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "ASf",
                runTime.timeName(),
                porousRegions[i],
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            porousRegions[i],
            dimensionedScalar("ASf", dimArea/dimVolume, 0.0),
            fvPatchFieldBase::extrapolatedCalculatedType()
        )
    );

    Info<<"*** Finished Constructing porous fields and thermophysical properties for region:[ "
    <<porousRegions[i].name()<<" ]"<<nl<<endl;
}

forAll(fluidRegions, i)
{
    if(meshToMeshPorous.set(i))
    {
        Info<<"Mapping field between fluid region: "
            <<fluidRegions[i].name()<<" and porous region: "
            <<meshToMeshPorous[i].tgtRegion().name()<<nl<<endl;

        tmp<scalarField> tmappedPorosity = 
            meshToMeshPorous[i].mapSrcToTgt
            (
                porousModels[i].porosity().field()
            );

        tmp<scalarField> tmappedASf = 
            meshToMeshPorous[i].mapSrcToTgt
            (
                heatTransferModels[i].Asf().field()
            );

        const scalarField& mappedPorosity = tmappedPorosity();
        const scalarField& mappedASf = tmappedASf();

        label regionI = 0;
        forAll(porousRegions, j)
        {
            if 
            (
                porousRegions[j].name()
                    == meshToMeshPorous[i].tgtRegion().name()
            )
            {
                regionI = j;
                break;
            }
        }

        volScalarField& porosityTgt = porosityPorous[regionI];
        volScalarField& ASfTgt = ASfPorous[regionI];        

        const labelListList& addrReverse = meshToMeshPorous[i].tgtToSrcCellAddr();
        const labelListList& addr = meshToMeshPorous[i].srcToTgtCellAddr();

        forAll(porosityTgt, celli)
        {
            if(addrReverse[celli].size())
            {
                porosityTgt[celli] = mappedPorosity[celli];
                ASfTgt[celli] = mappedASf[celli];
            }
        }

        porosityTgt.correctBoundaryConditions();
        ASfTgt.correctBoundaryConditions();

        const volScalarField& rhoTgt = thermoSolidPorous[regionI].rho();
        tmp<scalarField> tmappedRho
            = meshToMeshPorous[i].mapTgtToSrc
            (
                rhoTgt.field()
            );
        const scalarField& mappedRho = tmappedRho();
        volScalarField& rhoSrc = rhoSolid[i];

        forAll(rhoSrc, celli)
        {
            if(addr[celli].size())
            {
                rhoSrc[celli] = mappedRho[celli];
            }
        }

        rhoSrc.correctBoundaryConditions();
    }
}

Info<<"Constructor porous zone done"<<nl<<endl;
