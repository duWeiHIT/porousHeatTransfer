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

#include "phaseMultiBandAbsorptionEmission.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(phaseMultiBandAbsorptionEmission, 0);

        addToRunTimeSelectionTable
        (
            absorptionEmissionModel,
            phaseMultiBandAbsorptionEmission,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::phaseMultiBandAbsorptionEmission::
phaseMultiBandAbsorptionEmission
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    absorptionEmissionModel(dict, mesh),
    coeffsDict_(dict.subDict(typeName + "Coeffs")),
    emissivity_(),
    phasesAbsorptivities_(),
    phasesRefractiveIndices_()
{
    nBands_ = dict.topDict().get<label>("nBands");
    setAbsorptionEmission(dict,mesh);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::radiation::phaseMultiBandAbsorptionEmission::
~phaseMultiBandAbsorptionEmission()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void Foam::radiation::phaseMultiBandAbsorptionEmission::read
(
    const word& name,
    const entry& e,
    scalarList& list
) const
{
    ITstream& is = e.stream();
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
                <<" , not equal to the band number: "<<nBands_<<nl
                <<abort(FatalIOError);
        }
    }
}

void Foam::radiation::phaseMultiBandAbsorptionEmission::
setAbsorptionEmission
(
    const dictionary& dict,
    const fvMesh& mesh
)
{    
    read
    (
        "emissivity",
        coeffsDict_.lookupEntry("emissivity", keyType::LITERAL), 
        emissivity_
    );

    const dictionary& absorptionDicts = coeffsDict_.subDict("absorptivity");

    for (const entry& dEntry : absorptionDicts)
    {
        const word& key = dEntry.keyword();

        scalarList value;
        word message("Absorptivity in phase: " + key);
        read
        (
            message,
            dEntry, 
            value
        );

        phasesAbsorptivities_.insert(key, value);
    }

    const dictionary& refractiveIndexDicts = coeffsDict_.subDict("n");

    for(const entry& dEntry : refractiveIndexDicts)
    {
        const word& key = dEntry.keyword();

        scalarList value;
        word message("Refractive index in phase: " + key);
        read
        (
            message,
            dEntry, 
            value
        );

        phasesRefractiveIndices_.insert(key, value);
    }
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::phaseMultiBandAbsorptionEmission::aCont
(
    const label bandI
) const
{
    tmp<volScalarField> ta
    (
        new volScalarField
        (
            IOobject
            (
                "a",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedScalar(dimless/dimLength,Zero)
        )
    );

    scalarField& a = ta.ref().primitiveFieldRef();

    forAllConstIter(HashTable<scalarList>, phasesAbsorptivities_, iter)
    {
        const word key = iter.key();
        const scalarList& value = iter.val();
        const word phaseName = IOobject::groupName("alpha", key);

        const volScalarField& alpha = mesh_.lookupObject<volScalarField>(phaseName);

        a += alpha.primitiveField()*value[bandI];
    }

    return ta;
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::phaseMultiBandAbsorptionEmission::eCont
(
    const label bandI
) const
{
    tmp<volScalarField> te
    (
        new volScalarField
        (
            IOobject
            (
                "e",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedScalar("e", dimless/dimLength, emissivity_[bandI])
        )
    );

    return te;
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::phaseMultiBandAbsorptionEmission::ECont
(
    const label bandI
) const
{
    tmp<volScalarField> E
    (
        new volScalarField
        (
            IOobject
            (
                "E",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedScalar(dimMass/dimLength/pow3(dimTime), Zero)
        )
    );

    return E;
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::phaseMultiBandAbsorptionEmission::n
(
    const label bandI
) const
{
    tmp<volScalarField> tn
    (
        new volScalarField
        (
            IOobject
            (
                "refractiveIndex",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedScalar(dimless, 0.0)
        )
    );

    scalarField& n = tn.ref().primitiveFieldRef();

    forAllConstIter(HashTable<scalarList>, phasesRefractiveIndices_, iter)
    {
        const word key = iter.key();
        const scalarList& value = iter.val();
        const word phaseName = IOobject::groupName("alpha", key);

        const volScalarField& alpha = mesh_.lookupObject<volScalarField>(phaseName);

        n += alpha.primitiveField()*value[bandI];
    }

    return tn;
}
// ************************************************************************* //
