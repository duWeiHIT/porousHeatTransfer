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

#include "phaseAbsorptionEmission.H"            
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(phaseAbsorptionEmission, 0);

        addToRunTimeSelectionTable
        (
            absorptionEmissionModel,
            phaseAbsorptionEmission,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::phaseAbsorptionEmission::
phaseAbsorptionEmission
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    absorptionEmissionModel(dict, mesh),
    coeffsDict_(dict.subDict(typeName + "Coeffs")),
    e_("emissivity", dimless/dimLength, coeffsDict_),
    phasesAbsorptivity_(),
    phasesRefractiveIndex_()
{
    setAbsorptionEmission(mesh);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::radiation::phaseAbsorptionEmission::
~phaseAbsorptionEmission()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void Foam::radiation::phaseAbsorptionEmission::
setAbsorptionEmission(const fvMesh& mesh)
{
    const dictionary& absorptionDict =  coeffsDict_.subDict("absorptivity");
    for(const entry& dEntry:absorptionDict)
    {
       const word& key = dEntry.keyword();

       scalar value = dEntry.get<scalar>();

       phasesAbsorptivity_.insert(key, value);
    }
    const dictionary& refractiveIndexDict =  coeffsDict_.subDict("n");
    for(const entry& dEntry:refractiveIndexDict)
    {
       const word& key = dEntry.keyword();

       scalar value = dEntry.get<scalar>();

       phasesRefractiveIndex_.insert(key, value);
    }
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::phaseAbsorptionEmission::aCont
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
            dimensionedScalar(dimless/dimLength, Zero)
        )
    );

    scalarField& a = ta.ref().primitiveFieldRef();

    forAllConstIter(HashTable<scalar>, phasesAbsorptivity_, iter)
    {
        const word& key = iter.key();
        const scalar value = iter.val();

        const word phaseName = IOobject::groupName("alpha", key);

        const volScalarField& alpha = mesh_.lookupObject<volScalarField>(phaseName);

        a += alpha.primitiveField()*value;
    }

    return ta;
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::phaseAbsorptionEmission::eCont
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
           e_
        )
    );

    return te;
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::phaseAbsorptionEmission::ECont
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
Foam::radiation::phaseAbsorptionEmission::n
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

    forAllConstIter(HashTable<scalar>, phasesRefractiveIndex_, iter)
    {
        const word& key = iter.key();
        const scalar value = iter.val();

        const word phaseName = IOobject::groupName("alpha", key);

        const volScalarField& alpha = mesh_.lookupObject<volScalarField>(phaseName);

        n += alpha.primitiveField()*value;
    }

    return tn;
}
// ************************************************************************* //
