/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "fvDOM.H"                              /*有限体积法离散头文件*/
#include "absorptionEmissionModel.H"            /*吸收发射模型类头文件*/
#include "scatterModel.H"                       /*散射模型类头文件*/
#include "constants.H"                          /*数学常数头文件*/
#include "unitConversion.H"                     /*单位换算头文件*/
#include "fvm.H"                                /*有限体积法离散算子头文件*/
#include "addToRunTimeSelectionTable.H"         /*运行时选择表添加头文件*/

//dw::Add
#include "basicThermo.H"                        /*基本热力学模型类头文件*/
#include "binaryAbsorptionEmission.H"           /*二元吸收发射模型类头文件*/
//dw::End

using namespace Foam::constant;
using namespace Foam::constant::mathematical;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(fvDOM, 0);
        addToRadiationRunTimeSelectionTables(fvDOM);
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::radiation::fvDOM::rotateInitialRays(const vector& sunDir)
{
    // Rotate Y spherical cordinates to Sun direction.
    // Solid angles on the equator are better fit for planar radiation
    const tensor coordRot = rotationTensor(vector(0, 1, 0), sunDir);

    forAll(IRay_, rayId)
    {
        IRay_[rayId].dAve() = coordRot & IRay_[rayId].dAve();
        IRay_[rayId].d() = coordRot & IRay_[rayId].d();
    }
}


void Foam::radiation::fvDOM:: alignClosestRayToSun(const vector& sunDir)
{
    label SunRayId(-1);
    scalar maxSunRay = -GREAT;

    // Looking for the ray closest to the Sun direction
    forAll(IRay_, rayId)
    {
        const vector& iD = IRay_[rayId].d();
        scalar dir = sunDir & iD;
        if (dir > maxSunRay)
        {
            maxSunRay = dir;
            SunRayId = rayId;
        }
    }

    // Second rotation to align colimated radiation with the closest ray
    const tensor coordRot = rotationTensor(IRay_[SunRayId].d(), sunDir);

    forAll(IRay_, rayId)
    {
        IRay_[rayId].dAve() = coordRot & IRay_[rayId].dAve();
        IRay_[rayId].d() = coordRot & IRay_[rayId].d();
    }

    Info << "Sun direction : " << sunDir << nl << endl;
    Info << "Sun ray ID : " << SunRayId << nl << endl;
}


void Foam::radiation::fvDOM::updateRaysDir()
{
    solarCalculator_->correctSunDirection();
    const vector sunDir = solarCalculator_->direction();

    // First iteration
    if (updateTimeIndex_ == 0)
    {
        rotateInitialRays(sunDir);
        alignClosestRayToSun(sunDir);
    }
    else if (updateTimeIndex_ > 0)
    {
        alignClosestRayToSun(sunDir);
    }
}


void Foam::radiation::fvDOM::initialise()
{
    coeffs_.readIfPresent("useExternalBeam", useExternalBeam_);

    if (useExternalBeam_)
    {
        spectralDistributions_.reset
        (
            Function1<scalarField>::New
            (
                "spectralDistribution",
                coeffs_,
                &mesh_
            )
        );

        spectralDistribution_ =
            spectralDistributions_->value(mesh_.time().timeOutputValue());

        spectralDistribution_ =
            spectralDistribution_/sum(spectralDistribution_);

        const dictionary& solarDict = this->subDict("solarCalculatorCoeffs");
        solarCalculator_.reset(new solarCalculator(solarDict, mesh_));

        if (mesh_.nSolutionD() != 3)
        {
            FatalErrorInFunction
                << "External beam model only available in 3D meshes "
                << abort(FatalError);
        }

        if (solarCalculator_->diffuseSolarRad() > 0)
        {
            FatalErrorInFunction
                << "External beam model does not support Diffuse "
                << "Solar Radiation. Set diffuseSolarRad to zero"
                << abort(FatalError);
        }
        if (spectralDistribution_.size() != nBands_)
        {
            FatalErrorInFunction
                << "The epectral energy distribution has different bands "
                << "than the absoprtivity model "
                << abort(FatalError);
        }
    }

    // 3D
    if (mesh_.nSolutionD() == 3)
    {
        //- Set number of rays
        nRay_ = 4*nPhi_*nTheta_;

        IRay_.setSize(nRay_);
        
        //- Set angular increments
        const scalar deltaPhi = pi/(2*nPhi_);
        const scalar deltaTheta = pi/nTheta_;

        label i = 0;

        //- Loop over all rays and set the ray direction
        for (label n = 1; n <= nTheta_; n++)
        {
            for (label m = 1; m <= 4*nPhi_; m++)
            {
                scalar thetai = (2*n - 1)*deltaTheta/2.0;
                scalar phii = (2*m - 1)*deltaPhi/2.0;

                IRay_.set
                (
                    i,
                    new radiativeIntensityRay
                    (
                        *this,
                        mesh_,
                        phii,
                        thetai,
                        deltaPhi,
                        deltaTheta,
                        nBands_,
                        *absorptionEmission_,
                        blackBody_,
                        i
                    )
                );
                i++;
            }
        }
    }
    // 2D
    else if (mesh_.nSolutionD() == 2)
    {
        const scalar thetai = piByTwo;
        const scalar deltaTheta = pi;
        nRay_ = 4*nPhi_;
        IRay_.setSize(nRay_);
        const scalar deltaPhi = pi/(2.0*nPhi_);
        label i = 0;
        for (label m = 1; m <= 4*nPhi_; m++)
        {
            const scalar phii = (2*m - 1)*deltaPhi/2.0;
            IRay_.set
            (
                i,
                new radiativeIntensityRay
                (
                    *this,
                    mesh_,
                    phii,
                    thetai,
                    deltaPhi,
                    deltaTheta,
                    nBands_,
                    *absorptionEmission_,
                    blackBody_,
                    i
                )
            );
            i++;
        }
    }
    // 1D
    else
    {
        const scalar thetai = piByTwo;
        const scalar deltaTheta = pi;
        nRay_ = 2;
        IRay_.setSize(nRay_);
        const scalar deltaPhi = pi;
        label i = 0;
        for (label m = 1; m <= 2; m++)
        {
            const scalar phii = (2*m - 1)*deltaPhi/2.0;
            IRay_.set
            (
                i,
                new radiativeIntensityRay
                (
                    *this,
                    mesh_,
                    phii,
                    thetai,
                    deltaPhi,
                    deltaTheta,
                    nBands_,
                    *absorptionEmission_,
                    blackBody_,
                    i
                )
            );
            i++;
        }
    }

//dw::Modify and Add
    // Construct absorption field for each wavelength
    forAll(fluidAbsorp_, lambdaI)
    {
        fluidAbsorp_.set
        (
            lambdaI,
            new volScalarField
            (
                IOobject
                (
                    "aLambda_" + Foam::name(lambdaI) ,
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar(dimless/dimLength,Zero)
            )
        );

        sigmaLambda_.set
        (
            lambdaI,
            new volScalarField
            (
                IOobject
                (
                    "sigmaLambda_" + Foam::name(lambdaI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar(dimless/dimLength,Zero)
            )
        );
    }

    if(this->absorpPhaseLTNE())
    {
        if(!isA<binaryAbsorptionEmission>(absorptionEmission_()))
        {
            FatalErrorInFunction
            <<"Only the binaryAbsorptionEmission model is accessible for LTNE \n"
            <<" current model is: "<< absorptionEmission_->type()
            << exit(FatalError);
        }

        forAll(solidAbsorp_, lambdaI)
        {
            solidAbsorp_.set
            (
                lambdaI,
                new volScalarField
                (
                    IOobject
                    (
                        IOobject::groupName("aLambda_" + Foam::name(lambdaI), "solid"),
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh_,
                    dimensionedScalar(dimless/dimLength,Zero)
                )
            );
        }

        const volScalarField& TSolid = mesh_.lookupObject<volScalarField>(TSolidName());

        solidBlackBodyPtr_.reset(new blackBodyEmission(nBands_, TSolid));
    }

    if(scatter_->type() != "none")
    {
        includeScatter_ = true;
    }
     
//dw::End

    Info<< "fvDOM : Allocated " << IRay_.size()
        << " rays with average orientation:" << nl;

    if (useExternalBeam_)
    {
        // Rotate rays for Sun direction
        updateRaysDir();
    }

    scalar totalOmega = 0;
    forAll(IRay_, rayId)
    {
        if (omegaMax_ <  IRay_[rayId].omega())
        {
            omegaMax_ = IRay_[rayId].omega();
        }
        totalOmega += IRay_[rayId].omega();
        Info<< '\t' << IRay_[rayId].I().name() << " : " << "dAve : "
            << '\t' << IRay_[rayId].dAve() << " : " << "omega : "
            << '\t' << IRay_[rayId].omega() << " : " << "d : "
            << '\t' << IRay_[rayId].d() << nl;
    }

    Info << "Total omega : " << totalOmega << endl;

    Info<< endl;

    coeffs_.readIfPresent("useSolarLoad", useSolarLoad_);

    if (useSolarLoad_)
    {
        if (useExternalBeam_)
        {
            FatalErrorInFunction
                << "External beam with fvDOM can not be used "
                << "with the solar load model"
                << abort(FatalError);
        }
        const dictionary& solarDict = this->subDict("solarLoadCoeffs");
        solarLoad_.reset(new solarLoad(solarDict, T_));

        if (solarLoad_->nBands() != this->nBands())
        {
            FatalErrorInFunction
                << "Requested solar radiation with fvDOM. Using "
                << "different number of bands for the solar load is not allowed"
                << abort(FatalError);
        }

        Info<< "Creating Solar Load Model " << nl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::fvDOM::fvDOM(const volScalarField& T)
:
    radiationModel(typeName, T),
    G_
    (
        IOobject
        (
            "G",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE,
            IOobject::REGISTER
        ),
        mesh_,
        dimensionedScalar(dimMass/pow3(dimTime), Zero)
    ),
    qr_
    (
        IOobject
        (
            "qr",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE,
            IOobject::REGISTER
        ),
        mesh_,
        dimensionedScalar(dimMass/pow3(dimTime), Zero)
    ),
    qem_
    (
        IOobject
        (
            "qem",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimMass/pow3(dimTime), Zero)
    ),
    qin_
    (
        IOobject
        (
            "qin",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE,
            IOobject::REGISTER
        ),
        mesh_,
        dimensionedScalar(dimMass/pow3(dimTime), Zero)
    ),
    a_
    (
        IOobject
        (
            "a",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimless/dimLength, Zero)
    ),
    nTheta_(coeffs_.get<label>("nTheta")),
    nPhi_(coeffs_.get<label>("nPhi")),
    nRay_(0),
    fluidAbsorp_(nBands_),
    solidAbsorp_(nBands_),
    sigmaLambda_(nBands_),
    solidBlackBodyPtr_(),
    blackBody_(nBands_, T),
    IRay_(0),
    tolerance_
    (
        coeffs_.getOrDefaultCompat<scalar>
        (
            "tolerance",
            {{"convergence", 1712}},
            0
        )
    ),
    maxIter_(coeffs_.getOrDefault<label>("maxIter", 50)),
    omegaMax_(0),
    useSolarLoad_(false),
    solarLoad_(),
    meshOrientation_
    (
        coeffs_.getOrDefault<vector>("meshOrientation", Zero)
    ),
    useExternalBeam_(false),
    spectralDistribution_(),
    spectralDistributions_(),
    solarCalculator_(),
    updateTimeIndex_(0),
    includeScatter_(false)
{
    initialise();
}


Foam::radiation::fvDOM::fvDOM
(
    const dictionary& dict,
    const volScalarField& T
)
:
    radiationModel(typeName, dict, T),
    G_
    (
        IOobject
        (
            "G",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE,
            IOobject::REGISTER
        ),
        mesh_,
        dimensionedScalar(dimMass/pow3(dimTime), Zero)
    ),
    qr_
    (
        IOobject
        (
            "qr",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE,
            IOobject::REGISTER
        ),
        mesh_,
        dimensionedScalar(dimMass/pow3(dimTime), Zero)
    ),
    qem_
    (
        IOobject
        (
            "qem",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimMass/pow3(dimTime), Zero)
    ),
    qin_
    (
        IOobject
        (
            "qin",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE,
            IOobject::REGISTER
        ),
        mesh_,
        dimensionedScalar(dimMass/pow3(dimTime), Zero)
    ),
    a_
    (
        IOobject
        (
            "a",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimless/dimLength, Zero)
    ),
    nTheta_(coeffs_.get<label>("nTheta")),
    nPhi_(coeffs_.get<label>("nPhi")),
    nRay_(0),
    fluidAbsorp_(nBands_),
    solidAbsorp_(nBands_),
    sigmaLambda_(nBands_),
    solidBlackBodyPtr_(),
    blackBody_(nBands_, T),
    IRay_(0),
    tolerance_
    (
        coeffs_.getOrDefaultCompat<scalar>
        (
            "tolerance",
            {{"convergence", 1712}},
            0
        )
    ),
    maxIter_(coeffs_.getOrDefault<label>("maxIter", 50)),
    omegaMax_(0),
    useSolarLoad_(false),
    solarLoad_(),
    meshOrientation_
    (
        coeffs_.getOrDefault<vector>("meshOrientation", Zero)
    ),
    useExternalBeam_(false),
    spectralDistribution_(),
    spectralDistributions_(),
    solarCalculator_(),
    updateTimeIndex_(0),
    includeScatter_(false)
{
    initialise();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::radiation::fvDOM::read()
{
    if (radiationModel::read())
    {
        // Only reading solution parameters - not changing ray geometry
        coeffs_.readIfPresentCompat
        (
            "tolerance", {{"convergence", 1712}}, tolerance_
        );
        coeffs_.readIfPresent("maxIter", maxIter_);

        return true;
    }

    return false;
}


void Foam::radiation::fvDOM::calculate()
{
    // Update absorption coefficient fields
    absorptionEmission_->correct(fluidAbsorp_);

//dw::Add
    // Update scatter coefficient fields
    scatter_->correct(sigmaLambda_);

    
    if(this->absorpPhaseLTNE())
    {
        // Update absorption coefficient fields for solid phase
        absorptionEmission_->correct(solidAbsorp_);
        // Update solid black body emission
        solidBlackBodyPtr_->correct();
    }
//dw::End
    // Update black body emission for fluid phase
    blackBody_.correct();

    if (useSolarLoad_)
    {
        solarLoad_->calculate();
    }

    if (useExternalBeam_)
    {
        switch (solarCalculator_->sunDirectionModel())
        {
            case solarCalculator::mSunDirConstant:
            {
                break;
            }
            case solarCalculator::mSunDirTracking:
            {
                label updateIndex = label
                (
                    mesh_.time().value()
                   /solarCalculator_->sunTrackingUpdateInterval()
                );

                if (updateIndex > updateTimeIndex_)
                {
                    Info << "Updating Sun position..." << endl;
                    updateTimeIndex_ = updateIndex;
                    updateRaysDir();
                }
                break;
            }
        }
    }

    // Set rays convergence false
    List<bool> rayIdConv(nRay_, false);

    // Solve radiative intensity for each ray until convergence
    scalar maxResidual = 0;
    label radIter = 0;
    do
    {
        Info<< "Radiation solver iter: " << radIter << endl;

        radIter++;
        maxResidual = 0;
        forAll(IRay_, rayI)
        {
            if (!rayIdConv[rayI])
            {
                scalar maxBandResidual = IRay_[rayI].correct();
                maxResidual = max(maxBandResidual, maxResidual);

                if (maxBandResidual < tolerance_)
                {
                    rayIdConv[rayI] = true;
                }
            }
        }

    } while (maxResidual > tolerance_ && radIter < maxIter_);

    updateG();
}


Foam::tmp<Foam::volScalarField> Foam::radiation::fvDOM::Rp() const
{
    // Construct using contribution from first frequency band
    const volScalarField n = absorptionEmission_->n(0)();
    auto tRp = volScalarField::New
    (
        "Rp",
        IOobject::NO_REGISTER,
        (
            4*physicoChemical::sigma*n*n
           *(fluidAbsorp_[0] - absorptionEmission_->aDisp(0)())
           * blackBody_.deltaLambdaT(bands(0))
        )
    );
    auto& Rp = tRp.ref();

    // Add contributions over remaining frequency bands
    for (label j=1; j < nBands_; j++)
    {
        const volScalarField n = absorptionEmission_->n(j)();
        Rp +=
        (
            4*physicoChemical::sigma*n*n
           *(fluidAbsorp_[j] - absorptionEmission_->aDisp(j)())
           *blackBody_.deltaLambdaT(bands(j))
        );
    }

    return tRp;
}


Foam::tmp<Foam::DimensionedField<Foam::scalar, Foam::volMesh>>
Foam::radiation::fvDOM::Ru() const
{
    auto tRu = DimensionedField<scalar, volMesh>::New
    (
        "Ru",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimensionSet(1, -1, -3, 0, 0), Zero)
    );
    auto& Ru = tRu.ref();

    // Sum contributions over all frequency bands
    for (label j=0; j < nBands_; j++)
    {
        // Compute total incident radiation within frequency band
        tmp<DimensionedField<scalar, volMesh>> Gj
        (
            IRay_[0].ILambda(j)()*IRay_[0].omega()
        );

        for (label rayI=1; rayI < nRay_; rayI++)
        {
            Gj.ref() += IRay_[rayI].ILambda(j)()*IRay_[rayI].omega();
        }

        Ru += (fluidAbsorp_[j]() - absorptionEmission_->aDisp(j)()())*Gj
             - absorptionEmission_->ECont(j)()();
    }

    return tRu;
}

//dw::Add
Foam::tmp<Foam::fvScalarMatrix> 
Foam::radiation::fvDOM::phaseST
(
    volScalarField& T,
    const label phaseI
) const
{
    tmp<volScalarField> phaseAbsorp;

    tmp<volScalarField> tphaseRp
    = volScalarField::New
    (
        "phaseRp",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimensionSet(1, -1, -3, -4, 0), Zero)
    );

    volScalarField& phaseRp = tphaseRp.ref();

    tmp<volScalarField::Internal> tphaseRu = 
        volScalarField::Internal::New
        (
            "phaseRu",
            IOobject::NO_REGISTER,
            mesh_,
            dimensionedScalar(dimensionSet(1, -1, -3, 0, 0), Zero)
        );

    volScalarField::Internal& phaseRu = tphaseRu.ref();

    if(phaseI == 0)
    {
        for (label j = 0; j < nBands_; j++)
        {
            const volScalarField n = absorptionEmission_->model1().n(j)();
            phaseAbsorp = fluidAbsorp(j) - absorptionEmission_->model1().aDisp(j)();
            phaseRp += 4*(physicoChemical::sigma)
                *(
                    phaseAbsorp()*blackBody_.deltaLambdaT(bands(j))
                 )*n*n;
            
            // Compute total incident radiation within frequency band
            tmp<DimensionedField<scalar, volMesh>> Gj
            (
                IRay_[0].ILambda(j)()*IRay_[0].omega()
            );

            for (label rayI=1; rayI < nRay_; rayI++)
            {
                Gj.ref() += IRay_[rayI].ILambda(j)()*IRay_[rayI].omega();
            }

            phaseRu += phaseAbsorp().v()*Gj
                    - absorptionEmission_->model1().ECont(j)().v();
        }
    }
    else
    {
        for (label j = 0; j < nBands_; j++)
        {
            const volScalarField n = absorptionEmission_->model2().n(j)();
            phaseAbsorp = solidAbsorp(j) - absorptionEmission_->model2().aDisp(j)();
            phaseRp += 4*(physicoChemical::sigma)
                *(
                    phaseAbsorp()*solidBlackBodyPtr_->deltaLambdaT(bands(j))
                )*n*n;

            // Compute total incident radiation within frequency band
            tmp<DimensionedField<scalar, volMesh>> Gj
            (
                IRay_[0].ILambda(j)()*IRay_[0].omega()
            );

            for (label rayI=1; rayI < nRay_; rayI++)
            {
                Gj.ref() += IRay_[rayI].ILambda(j)()*IRay_[rayI].omega();
            }

            phaseRu += phaseAbsorp().v()*Gj
                    - absorptionEmission_->model2().ECont(j)().v();
        }
    }
    const volScalarField T3(pow3(T));
    return
    (
        phaseRu - fvm::Sp(4.0*phaseRp*T3, T) + 3.0*phaseRp*T3*T
    );
}

Foam::tmp<Foam::fvScalarMatrix> 
Foam::radiation::fvDOM::phaseSh
(
    const basicThermo& thermo,
    volScalarField& he,
    const label phaseI
) const
{
    tmp<volScalarField> phaseAbsorp;

    tmp<volScalarField> tphaseRp
    = volScalarField::New
    (
        "phaseRp",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimensionSet(1, -1, -3, -4, 0), Zero)
    );

    volScalarField& phaseRp = tphaseRp.ref();

    tmp<volScalarField::Internal> tphaseRu
    = volScalarField::Internal::New
    (
        "phaseRu",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimensionSet(1, -1, -3, 0, 0), Zero)
    );

    volScalarField::Internal& phaseRu = tphaseRu.ref();

    if(phaseI == 0)
    {
        for (label j = 0; j < nBands_; j++)
        {
            const volScalarField n = absorptionEmission_->model1().n(j)();
            phaseAbsorp = fluidAbsorp(j) - absorptionEmission_->model1().aDisp(j)();
            phaseRp += 4*(physicoChemical::sigma)
                *(
                    phaseAbsorp()*blackBody_.deltaLambdaT(bands(j))
                 )*n*n;
            
            // Compute total incident radiation within frequency band
            tmp<DimensionedField<scalar, volMesh>> Gj
            (
                IRay_[0].ILambda(j)()*IRay_[0].omega()
            );

            for (label rayI=1; rayI < nRay_; rayI++)
            {
                Gj.ref() += IRay_[rayI].ILambda(j)()*IRay_[rayI].omega();
            }

            phaseRu += phaseAbsorp().v()*Gj
                    - absorptionEmission_->model1().ECont(j)().v();
        }
    }
    else
    {
        for (label j = 0; j < nBands_; j++)
        {
            const volScalarField n = absorptionEmission_->model2().n(j)();
            phaseAbsorp = solidAbsorp(j) - absorptionEmission_->model2().aDisp(j)();
            phaseRp += 4*(physicoChemical::sigma)
                *(
                    phaseAbsorp()*solidBlackBodyPtr_->deltaLambdaT(bands(j))
                )*n*n;

            // Compute total incident radiation within frequency band
            tmp<DimensionedField<scalar, volMesh>> Gj
            (
                IRay_[0].ILambda(j)()*IRay_[0].omega()
            );

            for (label rayI=1; rayI < nRay_; rayI++)
            {
                Gj.ref() += IRay_[rayI].ILambda(j)()*IRay_[rayI].omega();
            }

            phaseRu += phaseAbsorp().v()*Gj
                    - absorptionEmission_->model2().ECont(j)().v();
        }
    }

    const volScalarField Cpv(thermo.Cpv());
    const volScalarField& T = thermo.T();
    const volScalarField T3(pow3(T));

    return
    (
        phaseRu
      - fvm::Sp(4.0*phaseRp*T3/Cpv, he)
      - phaseRp*T3*(T - 4.0*he/Cpv)
    );
}

void Foam::radiation::fvDOM::updateG()
{
    G_ = dimensionedScalar(dimMass/pow3(dimTime), Zero);
    qr_ = dimensionedScalar(dimMass/pow3(dimTime), Zero);
    qem_ = dimensionedScalar(dimMass/pow3(dimTime), Zero);
    qin_ = dimensionedScalar(dimMass/pow3(dimTime), Zero);

    forAll(IRay_, rayI)
    {
        IRay_[rayI].addIntensity();
        G_ += IRay_[rayI].I()*IRay_[rayI].omega();
        qr_.boundaryFieldRef() += IRay_[rayI].qr().boundaryField();
        qem_.boundaryFieldRef() += IRay_[rayI].qem().boundaryField();
        qin_.boundaryFieldRef() += IRay_[rayI].qin().boundaryField();
    }
}


void Foam::radiation::fvDOM::setRayIdLambdaId
(
    const word& name,
    label& rayId,
    label& lambdaId
) const
{
    // Assuming name is in the form: CHARS_rayId_lambdaId
    const auto i1 = name.find('_');
    const auto i2 = name.find('_', i1+1);

    rayId    = readLabel(name.substr(i1+1, i2-i1-1));
    lambdaId = readLabel(name.substr(i2+1));
}


const Foam::solarCalculator& Foam::radiation::fvDOM::solarCalc() const
{
    return solarCalculator_();
}


// ************************************************************************* //
