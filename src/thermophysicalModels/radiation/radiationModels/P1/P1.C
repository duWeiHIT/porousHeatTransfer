/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2020 OpenCFD Ltd.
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

#include "P1.H"                                     /*P1辐射模型类头文件*/
#include "fvmLaplacian.H"                           /*有限体积法拉普拉斯算子头文件*/
#include "fvmSup.H"                                 /*有限体积法源项算子头文件*/
#include "absorptionEmissionModel.H"                /*吸收发射模型类头文件*/
#include "scatterModel.H"                           /*散射模型类头文件*/
#include "constants.H"                              /*数学常数头文件*/
#include "addToRunTimeSelectionTable.H"             /*运行时选择表添加头文件*/

//dw::Add
#include "basicThermo.H"                             /*基本热力学模型类头文件*/
#include "binaryAbsorptionEmission.H"                /*二元吸收发射模型类头文件*/
//dw::End

using namespace Foam::constant;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //
const Foam::word
Foam::radiation::P1::incidentRadiationPrefix("GLambda");

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(P1, 0);
        addToRadiationRunTimeSelectionTables(P1);
    }
}
// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //
//dw::Add
void Foam::radiation::P1::initialise()
{
    if(this->absorpPhaseLTNE())
    {
        if(!isA<binaryAbsorptionEmission>(absorptionEmission_()))
        {
            FatalErrorInFunction
            <<"Only the binaryAbsorptionEmission model is accessible for LTNE \n"
            <<" current model is: "<< absorptionEmission_->type()
            << exit(FatalError);
        }
        
        const volScalarField& TSolid = mesh_.lookupObject<volScalarField>(TSolidName());

        solidBlackBodyPtr_.reset(new blackBodyEmission(nBands_, TSolid));
    }

    autoPtr<volScalarField> GDefaultPtr;

    //- Load the incident radiation in given wavelength bands
    forAll(GLambda_, lambdaI)
    {
        IOobject GHeader
        (
            incidentRadiationPrefix + "_" + Foam::name(lambdaI),
            mesh_.time().timeName(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        );

        // Check if field exists and can be read
        if (GHeader.typeHeaderOk<volScalarField>(true))
        {
            GLambda_.set
            (
                lambdaI,
                new volScalarField(GHeader, mesh_)
            );
        }
        else
        {
            // Demand driven load the IDefault field
            if (!GDefaultPtr)
            {
                GDefaultPtr.reset
                (
                    new volScalarField
                    (
                        IOobject
                        (
                            "GDefault",
                            mesh_.time().timeName(),
                            mesh_,
                            IOobject::MUST_READ,
                            IOobject::NO_WRITE
                        ),
                        mesh_
                    )
                );
            }

            // Reset the MUST_READ flag
            IOobject noReadHeader(GHeader);
            noReadHeader.readOpt(IOobject::NO_READ);

            GLambda_.set
            (
                lambdaI,
                new volScalarField(noReadHeader, GDefaultPtr())
            );

            //- Set initial value
            GLambda_[lambdaI] = 4.0*blackBody_.EbDeltaLambdaT(bands(lambdaI));
        }
    }
}
//dw::End
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::P1::P1(const volScalarField& T)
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
            IOobject::AUTO_WRITE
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
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimless/dimLength, Zero)
    ),
    E_
    (
        IOobject
        (
            "E",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimMass/dimLength/pow3(dimTime), Zero)
    ),
    blackBody_(nBands_, T),
    solidBlackBodyPtr_(nullptr),
    GLambda_(nBands_)
{
    initialise();
}


Foam::radiation::P1::P1(const dictionary& dict, const volScalarField& T)
:
    radiationModel(typeName, dict, T),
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
            IOobject::AUTO_WRITE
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
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimless/dimLength, Zero)
    ),
    E_
    (
        IOobject
        (
            "E",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimMass/dimLength/pow3(dimTime), Zero)
    ),
    blackBody_(nBands_, T),
    solidBlackBodyPtr_(nullptr),
    GLambda_(nBands_)
{
    initialise();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::radiation::P1::read()
{
    if (radiationModel::read())
    {
        // nothing to read
        return true;
    }

    return false;
}

void Foam::radiation::P1::setLambdaId(const word& name, label& lambdaId) const
{
    const auto i = name.find('_');
    lambdaId = readLabel(name.substr(i+1));
}

void Foam::radiation::P1::calculate()
{   
    volScalarField::Boundary& qrBf = qr_.boundaryFieldRef();

    const volScalarField::Boundary& GLambda0Bf = GLambda_[0].boundaryField();

    dimensionedScalar zero("zero",dimMass/pow3(dimTime), Zero);

    G_ == zero;

    forAll(mesh_.boundaryMesh(), patchi)
    {
        if (!GLambda0Bf[patchi].coupled())
        {
            qrBf[patchi] = 0.0;
        }
    }

    volScalarField gamma
    (
        IOobject
        (
            "gammaRad",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("gammaRad", dimLength, 1.0),
        fvPatchField<scalar>::zeroGradientType()
    );

    tmp<volScalarField> a1;
    tmp<volScalarField> a2;

    tmp<volScalarField> n1;
    tmp<volScalarField> n2;

    blackBody_.correct();

    if(this->absorpPhaseLTNE())
    {
        solidBlackBodyPtr_->correct();
    }

    for(label bandI = 0; bandI < nBands_; bandI++) 
    {
        //- Get absorption and emission coefficients for the band
        n1 = absorptionEmission_->n(bandI);
        a1 = absorptionEmission_->model1().aCont(bandI);
        a_ = absorptionEmission_->a(bandI);
        E_ = absorptionEmission_->E(bandI);

        //- Get effective scattering coefficient for the band
        const volScalarField sigmaEff(scatter_->sigmaEff(bandI));
        
        //- Get scattering phase function coefficients for the band
        const volScalarField A1(scatter_->A(bandI));
        const volScalarField f0(scatter_->f(bandI));

        const dimensionedScalar a0("a0", a_.dimensions(), ROOTVSMALL);

        //- Calculate the diffusion coefficient for the band
        gamma = 1.0/(3.0*(a_ + sigmaEff) - A1*(1.0 - f0)*sigmaEff + a0);
        gamma.correctBoundaryConditions();

        //- Get absorption and emission coefficients for the band for phase 2
        if(this->absorpPhaseLTNE())
        {
            a2 = absorptionEmission_->model2().aCont(bandI);
            n2 = absorptionEmission_->model2().n(bandI);
        }

        // Solve G transport equation
        fvScalarMatrix GEqn
        (
            fvm::laplacian(gamma, GLambda_[bandI])
            - fvm::Sp(a_, GLambda_[bandI])
            + 4.0*(
                    a1()*n1()*n1()*blackBody_.EbDeltaLambdaT(bands(bandI))
                )
            + E_
        );

        //- Add the source term for phase 2 if LTNE is enabled
        if(this->absorpPhaseLTNE())
        {
            GEqn += 4.0*a2()*n2()*n2()*solidBlackBodyPtr_->EbDeltaLambdaT(bands(bandI));
        }

        const solverPerformance GLambdaSol = solve
        (
            GEqn,
            mesh_.solver("GFinal")
        );

        G_ += GLambda_[bandI];

        const volScalarField::Boundary& GBfLambda = GLambda_[bandI].boundaryField();
        const volScalarField::Boundary& gammaBf = gamma.boundaryField();

        //- Update the radiative heat flux at the boundary for the band
        forAll(mesh_.boundaryMesh(), patchi)
        {
            if (!GLambda0Bf[patchi].coupled())
            {
                qrBf[patchi] -= gammaBf[patchi]*GBfLambda[patchi].snGrad();
            }
        }
    }

    //dw::Add
    // Update the incident radiation at the boundary for the band
    qin_.boundaryFieldRef() == G_.boundaryField();
    //dw::End
}

const Foam::radiation::blackBodyEmission& 
Foam::radiation::P1::solidBlackBody() const
{
    return *solidBlackBodyPtr_;
}

const Foam::radiation::blackBodyEmission& 
Foam::radiation::P1::blackBody() const
{
    return blackBody_;
}

Foam::tmp<Foam::fvScalarMatrix> 
Foam::radiation::P1::phaseST
(
    volScalarField& T,
    const label phaseI
) const
{
    tmp<volScalarField> phaseAbsorp;

    tmp<volScalarField::Internal> tphaseRu 
        = volScalarField::Internal::New
        (
            "phaseRu",
            IOobject::NO_REGISTER,
            mesh_,
            dimensionedScalar(dimensionSet(1, -1, -3, 0, 0), Zero)
        );
    volScalarField::Internal& phaseRu = tphaseRu.ref();

    tmp<volScalarField> tphaseRp
        = volScalarField::New
        (   
            "phaseRu",
            IOobject::NO_REGISTER,
            mesh_,
            dimensionedScalar(dimensionSet(1, -1, -3, -4, 0), Zero)
        );

    volScalarField& phaseRp = tphaseRp.ref();


    if(phaseI == 0)
    {
        forAll(GLambda_, bandI)
        {
            //- Calculate the emission terms coefficients for phase 1
            const volScalarField n = absorptionEmission_->model1().n(bandI)();
            phaseAbsorp = absorptionEmission_->model1().aCont(bandI);

            phaseRp += 4*(physicoChemical::sigma)
                    *(
                        phaseAbsorp()*blackBody_.deltaLambdaT(bands(bandI))
                    )*n*n;
            //- Calculate the absorption terms coefficients for phase 1
            phaseRu += phaseAbsorp().v()*GLambda_[bandI].v()
                    - absorptionEmission_->model1().ECont(bandI)().v();
        }
    }
    else
    {
        forAll(GLambda_, bandI)
        {
            //- Calculate the emission terms coefficients for phase 2
            const volScalarField n = absorptionEmission_->model2().n(bandI)();
            phaseAbsorp = absorptionEmission_->model2().aCont(bandI);
            phaseRp += 4*(physicoChemical::sigma)
                *(
                    phaseAbsorp()*solidBlackBodyPtr_->deltaLambdaT(bands(bandI))
                )*n*n;
            
            //- Calculate the absorption terms coefficients for phase 2
            phaseRu += phaseAbsorp().v()*GLambda_[bandI].v()
                    - absorptionEmission_->model2().ECont(bandI)().v();
        }
    }
    const volScalarField T3(pow3(T));
    return
    (
        phaseRu - fvm::Sp(4.0*phaseRp*T3, T) + 3.0*phaseRp*T3*T
    );
}


Foam::tmp<Foam::fvScalarMatrix> 
Foam::radiation::P1::phaseSh
(
    const basicThermo& thermo,
    volScalarField& he,
    const label phaseI
) const
{
    tmp<volScalarField> phaseAbsorp;

    tmp<volScalarField::Internal> tphaseRu 
    = volScalarField::Internal::New
    (
        "phaseRu",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimensionSet(1, -1, -3, 0, 0), Zero)
    );
    volScalarField::Internal& phaseRu = tphaseRu.ref();

    tmp<volScalarField> tphaseRp
    = volScalarField::New
    (   
        "phaseRu",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimensionSet(1, -1, -3, -4, 0), Zero)
    );

    volScalarField& phaseRp = tphaseRp.ref();

    forAll(GLambda_, bandI)
    {
        if(phaseI == 0)
        {
            //- Calculate the emission terms coefficients for phase 1
            const volScalarField n = absorptionEmission_->model1().n(bandI)();
            phaseAbsorp = absorptionEmission_->model1().aCont(bandI);

            phaseRp += 4*(physicoChemical::sigma)
                    *(
                        phaseAbsorp()*blackBody_.deltaLambdaT(bands(bandI))
                    )*n*n;
            
            //- Calculate the absorption terms coefficients for phase 1
            phaseRu += phaseAbsorp().v()*GLambda_[bandI].v()
                    - absorptionEmission_->model1().ECont(bandI)().v();
        }
        else
        {
            //- Calculate the emission terms coefficients for phase 2
            const volScalarField n = absorptionEmission_->model2().n(bandI)();
            phaseAbsorp = absorptionEmission_->model2().aCont(bandI);
            phaseRp += 4*(physicoChemical::sigma)
                *(
                    phaseAbsorp()*solidBlackBodyPtr_->deltaLambdaT(bands(bandI))
                )*n*n;
            
            //- Calculate the absorption terms coefficients for phase 2
            phaseRu += phaseAbsorp().v()*GLambda_[bandI].v()
                    - absorptionEmission_->model2().ECont(bandI)().v();   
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

Foam::tmp<Foam::volScalarField> Foam::radiation::P1::Rp() const
{
    const volScalarField n = absorptionEmission_->n(0)();
    
    auto tRp = volScalarField::New
    (
        "Rp",
        IOobject::NO_REGISTER,
        (
            4.0*physicoChemical::sigma*n*n
          * absorptionEmission_->aCont(0)
          * blackBody_.deltaLambdaT(bands(0))
        )
    );
    auto& Rp = tRp.ref();

    //- Add contributions over remaining frequency bands
    for (label j=1; j < nBands_; j++)
    {
        const volScalarField n = absorptionEmission_->n(j)();
        Rp +=
        (
            4.0*physicoChemical::sigma*n*n
           *absorptionEmission_->aCont(j)
           *blackBody_.deltaLambdaT(bands(j))
        );
    }

    return tRp;
}


Foam::tmp<Foam::DimensionedField<Foam::scalar, Foam::volMesh>>
Foam::radiation::P1::Ru() const
{
    auto tRu = DimensionedField<scalar, volMesh>::New
    (
        "Ru",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimensionSet(1, -1, -3, 0, 0), Zero)
    );
    auto& Ru = tRu.ref();

    //-Sum contributions over all frequency bands
    for (label j=0; j < nBands_; j++)
    {
        // Compute total incident radiation within frequency band
        Ru += absorptionEmission_->aCont(j)()()*GLambda_[j].v()
             - absorptionEmission_->ECont(j)()();
    }

    return tRu;
}

// ************************************************************************* //
