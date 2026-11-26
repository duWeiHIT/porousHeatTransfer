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

#include "porosityModelList.H"
#include "volFields.H"
#include "vectorField.H"
#include "geometricOneField.H"

// * * * * * * * * * * * * * Static Member Data  * * * * * * * * * * * * * * //
const Foam::Enum
<
    Foam::porosityModelList::UMethodType
>
Foam::porosityModelList::UMethodTypeNames_
{
    { UMethodType::mtDarcy, "Darcy" },
    { UMethodType::mtphyscial, "physical" }
};

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::porosityModelList::porosityModelList
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    PtrList<porosityModel>(),
    mesh_(mesh),
    method_
    (
        UMethodTypeNames_.getOrDefault
        (
            "velocityType", 
            dict, 
            UMethodType::mtDarcy
        )
    ),
    porosity_
    (
        IOobject
        (
            "porosity",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, 1.0),
        fvPatchFieldBase::extrapolatedCalculatedType()
    )
{
    reset(dict);
    active(true);

    //dw::Add
    forAll(*this, i)
    {
        this->operator[](i).calcPorosity(porosity_.field());
    }
    
    porosity_.correctBoundaryConditions();
    //dw::End
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::porosityModelList::active(const bool warn) const
{
    bool anyOk = false;
    forAll(*this, i)
    {
        anyOk = anyOk || this->operator[](i).active();
    }

    if (warn && this->size() && !anyOk)
    {
        Info<< "No porosity models active" << endl;
    }

    return anyOk;
}


void Foam::porosityModelList::reset(const dictionary& dict)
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
            const word& name = dEntry.keyword();
            const dictionary& modelDict = dEntry.dict();

            this->set
            (
                count++,
                porosityModel::New(name, mesh_, modelDict)
            );
        }
    }
}

//dw::Add
bool  Foam::porosityModelList::isDarcyVelocity() const
{
    if(method_ == UMethodType::mtDarcy)
    {
        return true;
    }
    else
    {
        return false;
    }
}

const Foam::volScalarField& 
Foam::porosityModelList::porosity() const
{
    return porosity_;
}
//dw::End

//dw::Modify
void Foam::porosityModelList::addResistance
(
    fvVectorMatrix& UEqn
)
{
    if(method_ == mtDarcy)
    {
        forAll(*this, i)
        {
            this->operator[](i).addResistance(UEqn);
        }
    }
    else
    {
        forAll(*this, i)
        {
            this->operator[](i).addResistance(UEqn, porosity_);
        }
    }
}


void Foam::porosityModelList::addResistance
(
    fvVectorMatrix& UEqn,
    const volScalarField& rho,
    const volScalarField& mu
)
{
    if(method_ == mtDarcy)
    {
        forAll(*this, i)
        {
            this->operator[](i).addResistance(UEqn, rho, mu);
        }
    }
    else
    {
        forAll(*this, i)
        {
            this->operator[](i).addResistance(UEqn, rho, mu, porosity_);
        }
    }
}


void Foam::porosityModelList::addResistance
(
    const fvVectorMatrix& UEqn,
    volTensorField& AU,
    bool correctAUprocBC
)
{
    if(method_ == mtDarcy)
    {
        forAll(*this, i)
        {
            this->operator[](i).addResistance(UEqn, AU, correctAUprocBC);
        }
    }
    else
    {
        forAll(*this, i)
        {
            this->operator[](i).addResistance(UEqn, porosity_, AU, correctAUprocBC);
        }
    }

}
//dw::End


bool Foam::porosityModelList::read(const dictionary& dict)
{
    bool allOk = true;
    forAll(*this, i)
    {
        porosityModel& pm = this->operator[](i);
        bool ok = pm.read(dict.subDict(pm.name()));
        allOk = (allOk && ok);
    }
    return allOk;
}


bool Foam::porosityModelList::writeData(Ostream& os) const
{
    forAll(*this, i)
    {
        os  << nl;
        this->operator[](i).writeData(os);
    }

    return os.good();
}

// * * * * * * * * * * * * * * * IOstream Operators  * * * * * * * * * * * * //

Foam::Ostream& Foam::operator<<
(
    Ostream& os,
    const porosityModelList& models
)
{
    models.writeData(os);
    return os;
}


// ************************************************************************* //
