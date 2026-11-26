/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

#include "cyclicFixedTemperatureFvPatchScalarField.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //


Foam::cyclicFixedTemperatureFvPatchScalarField::cyclicFixedTemperatureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    cyclicPatch_(refCast<const cyclicFvPatch>(p))
{}



Foam::cyclicFixedTemperatureFvPatchScalarField::cyclicFixedTemperatureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict, IOobjectOption::NO_READ),
    cyclicPatch_(refCast<const cyclicFvPatch>(p, dict))
{
    if (!isA<cyclicFvPatch>(p))
    {
        FatalIOErrorInFunction(dict)
            << "    patch type '" << p.type()
            << "' not constraint type ' cyclic ' "
            << "\n    for patch " << p.name()
            << " of field " << this->internalField().name()
            << " in file " << this->internalField().objectPath()
            << exit(FatalIOError);
    }

    this->readValueEntry(dict, IOobjectOption::MUST_READ);
}



Foam::cyclicFixedTemperatureFvPatchScalarField::cyclicFixedTemperatureFvPatchScalarField
(
    const cyclicFixedTemperatureFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    cyclicPatch_(refCast<const cyclicFvPatch>(p))
{}



Foam::cyclicFixedTemperatureFvPatchScalarField::cyclicFixedTemperatureFvPatchScalarField
(
    const cyclicFixedTemperatureFvPatchScalarField& ptf
)
:
    fixedValueFvPatchScalarField(ptf),
    cyclicPatch_(ptf.cyclicPatch_)
{}



Foam::cyclicFixedTemperatureFvPatchScalarField::cyclicFixedTemperatureFvPatchScalarField
(
    const cyclicFixedTemperatureFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF),
    cyclicPatch_(ptf.cyclicPatch_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void Foam::cyclicFixedTemperatureFvPatchScalarField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    const volScalarField& fld =     
        static_cast<const volScalarField&>
        (
            this->primitiveField()
        );
        
    Info<<"update region: "<<fld.mesh().name()<<" BC: "<<patch().name()<<endl;

    this->operator==(fld.boundaryField()[cyclicPatch_.neighbPatchID()]);

    fixedValueFvPatchScalarField::updateCoeffs();
}

Foam::tmp<Foam::scalarField> 
Foam::cyclicFixedTemperatureFvPatchScalarField::patchNeighbourField() const
{
    const scalarField& iField = this->primitiveField();
    const labelUList& nbrFaceCells = 
        cyclicPatch_.cyclicPatch().neighbPatch().faceCells();

    auto tpnf = tmp<scalarField>::New(this->size());
    auto& pnf = tpnf.ref();

    forAll(pnf, facei)
    {
        pnf[facei] = iField[nbrFaceCells[facei]];
    }
    
    return tpnf;
}


void Foam::cyclicFixedTemperatureFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    fvPatchField<scalar>::writeValueEntry(os);
}

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        cyclicFixedTemperatureFvPatchScalarField
    );
}
// ************************************************************************* //
