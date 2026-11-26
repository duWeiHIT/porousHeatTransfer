/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016 OpenCFD Ltd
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

#include "diffusiveViewFactorFixedValueFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "radiationModel.H"
#include "viewFactor.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::diffusiveViewFactorFixedValueFvPatchScalarField::
diffusiveViewFactorFixedValueFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    qroPtrs_(),
    TName_("T"),
    constTrad_(false),
    Trad_(p.size(), 0.0)
{}


Foam::radiation::diffusiveViewFactorFixedValueFvPatchScalarField::
diffusiveViewFactorFixedValueFvPatchScalarField
(
    const diffusiveViewFactorFixedValueFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    qroPtrs_(ptf.qroPtrs_.clone(patch().patch())),
    TName_("T"),
    constTrad_(ptf.constTrad_),
    Trad_(ptf.Trad_, mapper)
{}


Foam::radiation::diffusiveViewFactorFixedValueFvPatchScalarField::
diffusiveViewFactorFixedValueFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict, IOobjectOption::NO_READ),
    TName_(dict.getOrDefault<word>("T", "T")),
    constTrad_(dict.getOrDefault("constTrad", false)),
    Trad_(constTrad_ ? scalarField("Trad", dict, p.size()) : scalarField(p.size(), 0.0))
{
    IOdictionary radiationDict
    (
        IOobject
        (
            radiationModel::radiationDict_,
            iF.mesh().time().constant(),
            iF.mesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );

    label nBands = radiationDict.getOrDefault<label>("nBands", 1);
    qroPtrs_.resize_null(nBands);

    if(qroPtrs_.size() == 1)
    {
        qroPtrs_.set
        (
            0,
            PatchFunction1<scalar>::New(patch().patch(), "qro", dict)
        );
    }
    else
    {
        for(label bandI = 0; bandI < nBands; bandI++)
        {
            qroPtrs_.set
            (
                bandI,
                PatchFunction1<scalar>::New(patch().patch(), "qro_" + name(bandI), dict)
            );
        }
    }

    if (!this->readValueEntry(dict))
    {
         fvPatchScalarField::operator=(Zero);
    }
}


Foam::radiation::diffusiveViewFactorFixedValueFvPatchScalarField::
diffusiveViewFactorFixedValueFvPatchScalarField
(
    const diffusiveViewFactorFixedValueFvPatchScalarField& ptf
)
:
    fixedValueFvPatchScalarField(ptf),
    qroPtrs_(ptf.qroPtrs_),
    TName_(ptf.TName_),
    constTrad_(ptf.constTrad_),
    Trad_(ptf.Trad_)
{}


Foam::radiation::diffusiveViewFactorFixedValueFvPatchScalarField::
diffusiveViewFactorFixedValueFvPatchScalarField
(
    const diffusiveViewFactorFixedValueFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF),
    qroPtrs_(ptf.qroPtrs_),
    TName_(ptf.TName_),
    constTrad_(ptf.constTrad_),
    Trad_(ptf.Trad_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::radiation::diffusiveViewFactorFixedValueFvPatchScalarField::
autoMap
(
    const fvPatchFieldMapper& m
)
{
    fixedValueFvPatchScalarField::autoMap(m);

    forAll(qroPtrs_, bandI)
    {
        qroPtrs_[bandI].autoMap(m);
    }
    
    Trad_.autoMap(m);

    if(Trad_.size() && Trad_[0] > 0.0)
    {
        constTrad_ = true;
    }
}


void Foam::radiation::diffusiveViewFactorFixedValueFvPatchScalarField::rmap
(
    const fvPatchScalarField& ptf,
    const labelList& addr
)
{
    fixedValueFvPatchScalarField::rmap(ptf, addr);

    const diffusiveViewFactorFixedValueFvPatchScalarField& mrptf =
        refCast<const diffusiveViewFactorFixedValueFvPatchScalarField>(ptf);
    
    forAll(qroPtrs_, bandI)
    {
       qroPtrs_[bandI].rmap(mrptf.qroPtrs_[bandI], addr);
    }

    Trad_.rmap(mrptf.Trad_, addr);
    
    if(Trad_.size() && Trad_[0] > 0.0)
    {
        constTrad_ = true;
    }
}


void Foam::radiation::diffusiveViewFactorFixedValueFvPatchScalarField::
updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    if (debug)
    {
        scalar Q = gSum((*this)*patch().magSf());

        Info<< patch().boundaryMesh().mesh().name() << ':'
            << patch().name() << ':'
            << this->internalField().name() << " <- "
            << " heat transfer rate:" << Q
            << " wall radiative heat flux "
            << " min:" << gMin(*this)
            << " max:" << gMax(*this)
            << " avg:" << gAverage(*this)
            << endl;
    }
}


Foam::tmp<Foam::scalarField> Foam::radiation::
diffusiveViewFactorFixedValueFvPatchScalarField::qro(label bandI) const
{
    // auto tqrt = tmp<scalarField>::New(qro_);

    tmp<scalarField> tqrt = qroPtrs_[bandI].value(this->db().time().timeOutputValue());

    const viewFactor& radiation =
        db().lookupObject<viewFactor>("radiationProperties");

    if (radiation.useSolarLoad())
    {
        tqrt.ref() += patch().lookupPatchField<volScalarField>
        (
            radiation.primaryFluxName_ + "_"  + name(bandI)
        );

        word qSecName = radiation.relfectedFluxName_ + "_" + name(bandI);

        if (this->db().foundObject<volScalarField>(qSecName))
        {
            const volScalarField& qSec =
                this->db().lookupObject<volScalarField>(qSecName);

            tqrt.ref() += qSec.boundaryField()[patch().index()];
        }
    }

    return tqrt;
}

const Foam::scalarField& Foam::radiation::
diffusiveViewFactorFixedValueFvPatchScalarField::Tp() const
{
    if(constTrad_)
    {
        return Trad_;
    }
    else
    {   
        return patch().lookupPatchField<volScalarField>(TName_);
    }
}

void Foam::radiation::diffusiveViewFactorFixedValueFvPatchScalarField::
write
(
    Ostream& os
) const
{
    fixedValueFvPatchField<scalar>::write(os);

    if(constTrad_)
    {
        Trad_.writeEntry("Trad", os);
    }

    forAll(qroPtrs_, bandi)
    {
        qroPtrs_[bandi].writeData(os);
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace radiation
{
    makePatchTypeField
    (
        fvPatchScalarField,
        diffusiveViewFactorFixedValueFvPatchScalarField
    );
}
}


// ************************************************************************* //
