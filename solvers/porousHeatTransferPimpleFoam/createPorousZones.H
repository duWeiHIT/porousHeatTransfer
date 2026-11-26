    
    Info<< "\n Reading porous solid phase properties"<< endl;

    volScalarField Ts
    (
        IOobject
        (
            "T.solid",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    IOporosityModelList pZones(mesh);

    const dictionary& dict = pZones;

    porousHeatTransferModels heatTransfer(mesh, dict, pZones.isDarcyVelocity());

    const volScalarField& porosity = pZones.porosity();

    const volScalarField& hsf = heatTransfer.hsf();

    const volScalarField& Asf = heatTransfer.Asf();

    tmp<surfaceInterpolationScheme<scalar>> interpolateSchemePtr
    (
        surfaceInterpolationScheme<scalar>::New
        (
            mesh,
            phi,
            mesh.interpolationScheme("reconstruct(porosity)")
        ),
        true
    );

    Info<<"reconstructor porosity based mass flux\n"<<endl;

    surfaceScalarField phiByPorosity
    (
        IOobject
        (
            "phiByPorosity",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        phi
    );

    autoPtr<solidThermo> thermoPtr(solidThermo::New(mesh, "solid"));

    solidThermo& sThermo = thermoPtr();

    autoPtr<coordinateSystem> coordinatesPtr;
    autoPtr<volSymmTensorField> tKappa;

    if (!sThermo.isotropic())
    {
        Info<< "Adding coordinateSystem\n" << endl;
        coordinatesPtr = coordinateSystem::New
        (
            mesh,
            thermo,
            coordinateSystem::typeName_()
        );

        tmp<volVectorField> tkappa = sThermo.Kappa();

        tKappa.reset
        (
            new volSymmTensorField
            (
                IOobject
                (
                    "Kappa",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedSymmTensor(tkappa().dimensions(), Zero),
                zeroGradientFvPatchSymmTensorField::typeName
            )
        );
        volSymmTensorField& Kappa = *tKappa;

        Kappa.primitiveFieldRef() =
            coordinatesPtr->transformPrincipal
            (
                mesh.cellCentres(),
                tkappa()
            );
        Kappa.correctBoundaryConditions();
    }
