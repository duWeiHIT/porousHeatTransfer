    // Initialise solid field pointer lists
    PtrList<coordinateSystem> coordinateSolid(solidRegions.size());
    // PtrList<volScalarField> TSolid(solidRegions.size());
    PtrList<solidThermo> thermoSolid(solidRegions.size());
    PtrList<radiation::radiationModel> radiationSolid(solidRegions.size());
    PtrList<fv::options> solidHeatSources(solidRegions.size());
    PtrList<volSymmTensorField> aniAlphaSolid(solidRegions.size());

    // Populate solid field pointer lists
    forAll(solidRegions, i)
    {
        Info<<"*** Reading solid fields and thermophysical properties for region:[ "
            <<solidRegions[i].name()<<" ]"<<nl<<endl;

        Info<< "    Adding to thermos\n" << endl;
        thermoSolid.set(i, solidThermo::New(solidRegions[i]));

        Info<< "    Adding to radiations\n" << endl;
        radiationSolid.set(i, radiation::radiationModel::New(thermoSolid[i].T()));

        Info<< "    Adding fvOptions\n" << endl;
        solidHeatSources.set
        (
            i,
            new fv::options(solidRegions[i])
        );

        if (!thermoSolid[i].isotropic())
        {
            Info<< "    Adding coordinateSystems\n" << endl;
            coordinateSolid.set
            (
                i,
                coordinateSystem::New
                (
                    solidRegions[i],
                    thermoSolid[i],
                    coordinateSystem::typeName_()
                )
            );

            tmp<volVectorField> tKappaByCp = 
                thermoSolid[i].Kappa()/thermoSolid[i].Cp();

            aniAlphaSolid.set
            (
                i,
                new volSymmTensorField
                (
                    IOobject
                    (
                        "Anialpha",
                        runTime.timeName(),
                        solidRegions[i],
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    solidRegions[i],
                    dimensionedSymmTensor(tKappaByCp().dimensions(), Zero),
                    fvPatchFieldBase::zeroGradientType()
                )
            );

            aniAlphaSolid[i].primitiveFieldRef() =
                coordinateSolid[i].transformPrincipal
                (
                    solidRegions[i].cellCentres(),
                    tKappaByCp()
                );
            aniAlphaSolid[i].correctBoundaryConditions();
        }
    }
