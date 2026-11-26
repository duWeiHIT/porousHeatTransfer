/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2021 OpenCFD Ltd.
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

#include "radiationModel.H"                     /*辐射模型类头文件*/
#include "absorptionEmissionModel.H"            /*吸收发射模型类头文件*/
#include "scatterModel.H"                       /*散射模型类头文件*/
#include "sootModel.H"                          /*烟尘模型类头文件*/
#include "fvmSup.H"                             /*有限体积源项*/
#include "basicThermo.H"                        /*基本热力学模型类头文件*/

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(radiationModel, 0);
        defineRunTimeSelectionTable(radiationModel, T);
        defineRunTimeSelectionTable(radiationModel, dictionary);
    }
}

const Foam::word Foam::radiation::radiationModel::externalRadHeatFieldName_ =
    "qrExt";

const Foam::word Foam::radiation::radiationModel::primaryFluxName_ =
    "qprimaryRad";

const Foam::word Foam::radiation::radiationModel::relfectedFluxName_ =
    "qreflective";

//dw::Add
const Foam::word Foam::radiation::radiationModel::radiationDict_ =
    "radiationProperties";
//dw::End
// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::IOobject Foam::radiation::radiationModel::createIOobject
(
    const fvMesh& mesh
) const
{
    IOobject io
    (
        radiationDict_,
        mesh.time().constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    );

    if (io.typeHeaderOk<IOdictionary>(true))
    {
        io.readOpt(IOobject::MUST_READ_IF_MODIFIED);
    }
    else
    {
        io.readOpt(IOobject::NO_READ);
    }

    return io;
}

void Foam::radiation::radiationModel::initialise()
{
    if (radiation_)
    {
        bands_[0] = vector2D::one;

        if(nBands_ != 1)
        {
            (*this).readEntry("bandLimits", bands_);

            if(bands_.size() != nBands_)
            {
                FatalErrorInFunction
                    <<"The size of band: "<<bands_.size()
                    <<" is not equal to the band specific: "
                    <<nBands_<<abort(FatalError);
            }

            totalWaveLength_ = 0.0;

            forAll(bands_,bandi)
            {
                totalWaveLength_ += bands_[bandi].y() - bands_[bandi].x();
            }
        }

        Info<<"bands = "<<bands_<<endl;

        solverFreq_ = max(1, getOrDefault<label>("solverFreq", 1));

        if (this->found("absorptionEmissionModel"))
        {
            absorptionEmission_.reset
            (
                absorptionEmissionModel::New(*this, mesh_).ptr()
            );
        }

        if (this->found("scatterModel"))
        {
            scatter_.reset(scatterModel::New(*this, mesh_).ptr());
        }

        if (this->found("sootModel"))
        {
            soot_.reset(sootModel::New(*this, mesh_).ptr());
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
//dw::Modify
Foam::radiation::radiationModel::radiationModel
(
    const volScalarField& T
)
:
    IOdictionary
    (
        IOobject
        (
            radiationDict_,
            T.time().constant(),
            T.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        )
    ),
    mesh_(T.mesh()),
    time_(T.time()),
    T_(T),
    radiation_(false),
    coeffs_(),
    solverFreq_(0),
    firstIter_(true),
    nBands_(getOrDefault<label>("nBands", 1)),
    absorptionEmission_(nullptr),
    scatter_(nullptr),
    soot_(nullptr),
    bands_(1),
    totalWaveLength_(1),
    TSolidName_(),
    absorpPhaseLTNE_(getOrDefault<bool>("absorpPhaseLTNE", false))
{
    if(absorpPhaseLTNE_)
    {
        TSolidName_ = get<word>("TSolidName");
    }
}

Foam::radiation::radiationModel::radiationModel
(
    const word& type,
    const volScalarField& T
)
:
    IOdictionary(createIOobject(T.mesh())),
    mesh_(T.mesh()),
    time_(T.time()),
    T_(T),
    radiation_(getOrDefault("radiation", true)),
    coeffs_(subOrEmptyDict(type + "Coeffs")),
    solverFreq_(1),
    firstIter_(true),
    nBands_(getOrDefault<label>("nBands", 1)),
    absorptionEmission_(nullptr),
    scatter_(nullptr),
    soot_(nullptr),
    bands_(1),
    totalWaveLength_(1),
    TSolidName_(),
    absorpPhaseLTNE_(getOrDefault<bool>("absorpPhaseLTNE", false))
{
    if(absorpPhaseLTNE_)
    {
        TSolidName_ = get<word>("TSolidName");
    }

    if (readOpt() == IOobject::NO_READ)
    {
        radiation_ = false;
    }

    initialise();
}

Foam::radiation::radiationModel::radiationModel
(
    const word& type,
    const dictionary& dict,
    const volScalarField& T
)
:
    IOdictionary
    (
        IOobject
        (
            radiationDict_,
            T.time().constant(),
            T.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        dict
    ),
    mesh_(T.mesh()),
    time_(T.time()),
    T_(T),
    radiation_(getOrDefault("radiation", true)),
    coeffs_(subOrEmptyDict(type + "Coeffs")),
    solverFreq_(1),
    firstIter_(true),
    nBands_(getOrDefault<label>("nBands", 1)),
    absorptionEmission_(nullptr),
    scatter_(nullptr),
    soot_(nullptr),
    bands_(1),
    totalWaveLength_(1),
    TSolidName_(),
    absorpPhaseLTNE_(getOrDefault<bool>("absorpPhaseLTNE", false))
{
    if(absorpPhaseLTNE_)
    {
        TSolidName_ = get<word>("TSolidName");
    }
    
    initialise();
}
//dw::End
// * * * * * * * * * * * * * * * * Destructor    * * * * * * * * * * * * * * //

Foam::radiation::radiationModel::~radiationModel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::radiation::radiationModel::read()
{
    if (regIOobject::read())
    {
        readEntry("radiation", radiation_);
        coeffs_ = subOrEmptyDict(type() + "Coeffs");

        solverFreq_ = getOrDefault<label>("solverFreq", 1);
        solverFreq_ = max(1, solverFreq_);

        return true;
    }

    return false;
}


void Foam::radiation::radiationModel::correct()
{
    if (!radiation_)
    {
        return;
    }

    if (firstIter_ || (time_.timeIndex() % solverFreq_ == 0))
    {
        calculate();
        firstIter_ = false;
    }

    if (soot_)
    {
        soot_->correct();
    }
}


Foam::tmp<Foam::fvScalarMatrix> Foam::radiation::radiationModel::Sh
(
    const basicThermo& thermo,
    const volScalarField& he
) const
{
    const volScalarField Cpv(thermo.Cpv());
    const volScalarField T3(pow3(T_));

    return
    (
        Ru()
      - fvm::Sp(4.0*Rp()*T3/Cpv, he)
      - Rp()*T3*(T_ - 4.0*he/Cpv)
    );
}


Foam::tmp<Foam::fvScalarMatrix> Foam::radiation::radiationModel::ST
(
    const dimensionedScalar& rhoCp,
    volScalarField& T
) const
{
    const volScalarField T3(pow3(T));
    return
    (
        Ru()/rhoCp
      - fvm::Sp(4.0*Rp()*T3/rhoCp, T) + 3.0*Rp()*T3*T/rhoCp
    );
}

Foam::tmp<Foam::fvScalarMatrix> Foam::radiation::radiationModel::ST
(
    const volScalarField& rhoCp,
    volScalarField& T
) const
{
    const volScalarField T3(pow3(T));
    return
    (
        Ru()/rhoCp
      - fvm::Sp(4.0*Rp()*T3/rhoCp, T) + 3.0*Rp()*T3*T/rhoCp
    );
}

Foam::tmp<Foam::fvScalarMatrix> Foam::radiation::radiationModel::ST
(
    tmp<volScalarField> trhoCp,
    volScalarField& T
) const
{

    tmp<fvScalarMatrix> radSource = ST(trhoCp.cref(), T);

    trhoCp.clear();

    return radSource;
}


Foam::tmp<Foam::fvScalarMatrix> Foam::radiation::radiationModel::ST
(
    volScalarField& T
) const
{
    const volScalarField T3(pow3(T));
    return
    (
        Ru()
      - fvm::Sp(4.0*Rp()*T3, T) + 3.0*Rp()*T3*T
    );
}

//dw::Add
Foam::tmp<Foam::fvScalarMatrix> Foam::radiation::radiationModel::phaseST
(
    volScalarField& T,
    const label phaseI
) const
{
    // NotImplemented;
    tmp<fvScalarMatrix> tfvm
    (
        new fvScalarMatrix
        (
            T,
           dimEnergy/dimTime
        )
    );
    
    return tfvm;
}

Foam::tmp<Foam::fvScalarMatrix> Foam::radiation::radiationModel::phaseSh
(
    const basicThermo& thermo,
    volScalarField& he,
    const label phaseI
) const
{
    // NotImplemented;
    tmp<fvScalarMatrix> tfvm
    (
        new fvScalarMatrix
        (
           he,
           dimEnergy/dimTime
        )
    );
    
    return tfvm;
}

//dw::End
const Foam::radiation::absorptionEmissionModel&
Foam::radiation::radiationModel::absorptionEmission() const
{
    if (!absorptionEmission_)
    {
        FatalErrorInFunction
            << "Requested radiation absorptionEmission model, but model is "
            << "not activate" << abort(FatalError);
    }

    return *absorptionEmission_;
}

const Foam::radiation::scatterModel&
Foam::radiation::radiationModel::scatter() const
{
    if (!scatter_)
    {
        FatalErrorInFunction
            << "Requested radiation scatter model, but model is "
            << "not activate" << abort(FatalError);
    }

    return *scatter_;
}


const Foam::radiation::sootModel&
Foam::radiation::radiationModel::soot() const
{
    if (!soot_)
    {
        FatalErrorInFunction
            << "Requested radiation sootModel model, but model is "
            << "not activate" << abort(FatalError);
    }

    return *soot_;
}


//dw::Add
Foam::label Foam::radiation::radiationModel::nBands() const
{
    return nBands_;
}

bool Foam::radiation::radiationModel::Gray() const
{
    return nBands_ == 1;
}

const Foam::vector2D&
Foam::radiation::radiationModel::bands(const label i) const
{
    return bands_[i];
}

Foam::scalar Foam::radiation::radiationModel::totalWaveLength()
{
    return totalWaveLength_;
}
//dw::End


// ************************************************************************* //
