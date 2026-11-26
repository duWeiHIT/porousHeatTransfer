/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2012-2014 OpenFOAM Foundation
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

#include "porousHeatTransferModels.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::porousHeatTransferModels::porousHeatTransferModels
(
    const fvMesh& mesh, 
    const dictionary& dict,
    const bool DarcyVelcoty
)
:
    PtrList<porousHeatTransferModel>(),
    mesh_(mesh),
    porosity_(mesh.lookupObject<volScalarField>("porosity")),
    Asf_
    (
        IOobject
        (
            "Asf_porous",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless/dimLength, 0.0),
        fvPatchFieldBase::extrapolatedCalculatedType()
    ),
    hsf_
    (
        IOobject
        (
            "hsf_porous",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimArea/dimTemperature, 0.0),
        fvPatchFieldBase::extrapolatedCalculatedType()
    )
{
    reset(dict);
    active(true);

    forAll(*this, i)
    {
        this->operator[](i).calcAsf(Asf_.field());
        this->operator[](i).DarcyVelocity(DarcyVelcoty);
    }

    Asf_.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::porousHeatTransferModels::active(const bool warn) const
{
    bool anyOk = false;
    forAll(*this, i)
    {
        anyOk = anyOk || this->operator[](i).active();
    }

    if (warn && this->size() && !anyOk)
    {
        Info<< "No porosity heat transfer models active" << endl;
    }

    return anyOk;
}


void Foam::porousHeatTransferModels::reset(const dictionary& dict)
{
    label count = 0;
    for (const entry& dEntry : dict)
    {
        if (dEntry.isDict())
        {
            ++count;
        }
    }

    this->resize(count);

    count = 0;
    for (const entry& dEntry : dict)
    {
        if (dEntry.isDict())
        {
            const dictionary& modelDict = dEntry.dict();

            this->set
            (
                count++,
                porousHeatTransferModel::New(mesh_, modelDict)
            );
        }
    }
}

void Foam::porousHeatTransferModels::update()
{
    forAll(*this, i)
    {
        this->operator[](i).update(hsf_.field(), porosity_.field(), Asf_.field());
    }

    hsf_.correctBoundaryConditions();
}

const Foam::volScalarField& 
Foam::porousHeatTransferModels::Asf() const
{
    return Asf_;
}

const Foam::volScalarField& 
Foam::porousHeatTransferModels::hsf() const 
{
    return hsf_;
}


// ************************************************************************* //
