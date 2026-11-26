/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2019 OpenCFD Ltd.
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

#include "multiBandAbsorptionEmission.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(multiBandAbsorptionEmission, 0);

        addToRunTimeSelectionTable
        (
            absorptionEmissionModel,
            multiBandAbsorptionEmission,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::multiBandAbsorptionEmission::multiBandAbsorptionEmission
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    absorptionEmissionModel(dict, mesh),
    coeffsDict_(dict.subDict(typeName + "Coeffs")),
    absorptivity_(),
    emissivity_(),
    refractiveIndex_()
{
    nBands_ = dict.topDict().get<label>("nBands");

    read("absorptivity", absorptivity_);

    read("emissivity", emissivity_);

    read("n", refractiveIndex_);
}



// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::radiation::multiBandAbsorptionEmission::
~multiBandAbsorptionEmission()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void Foam::radiation::multiBandAbsorptionEmission::read
(
    const word& name,
    scalarList& list
) const
{
    const entry& eptr = coeffsDict_.lookupEntry(name, keyType::LITERAL);
    ITstream& is = eptr.stream();

    token firstToken(is);

    if (firstToken.isWord("uniform"))
    {
        if(list.size() != nBands_)
        {
            list.resize(nBands_, 0.0);
        }
        
        list = pTraits<scalar>(is);
    }
    else
    {
        is >> list;

        //- Check size
        if(list.size() != nBands_)
        {
            FatalErrorInFunction
                <<"The size of " <<name<<" is: "<<list.size()
                <<" ,not equal to the band number: "<<nBands_<<nl
                <<abort(FatalIOError);
        }
    }
}

//dw::End

Foam::tmp<Foam::volScalarField>
Foam::radiation::multiBandAbsorptionEmission::aCont
(
    const label bandI
) const
{
    return volScalarField::New
    (
        "a",
        IOobject::NO_REGISTER,
        mesh(),
        dimensionedScalar("a", dimless/dimLength, absorptivity_[bandI])
    );
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::multiBandAbsorptionEmission::eCont
(
    const label bandI
) const
{
    return volScalarField::New
    (
        "e",
        IOobject::NO_REGISTER,
        mesh(),
        dimensionedScalar("e", dimless/dimLength, emissivity_[bandI])
    );
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::multiBandAbsorptionEmission::ECont
(
    const label bandI
) const
{
    return volScalarField::New
    (
        "E",
        IOobject::NO_REGISTER,
        mesh(),
        dimensionedScalar(dimMass/dimLength/pow3(dimTime), Zero)
    );
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::multiBandAbsorptionEmission::n
(
    const label bandI
) const
{
    return volScalarField::New
    (
        "refractiveIndex",
        IOobject::NO_REGISTER,
        mesh(),
        dimensionedScalar(dimless, refractiveIndex_[bandI])
    );
}


// ************************************************************************* //
