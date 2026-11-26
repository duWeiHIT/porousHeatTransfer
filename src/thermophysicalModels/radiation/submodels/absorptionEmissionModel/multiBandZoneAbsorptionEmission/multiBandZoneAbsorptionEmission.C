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

#include "multiBandZoneAbsorptionEmission.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(multiBandZoneAbsorptionEmission, 0);

        addToRunTimeSelectionTable
        (
            absorptionEmissionModel,
            multiBandZoneAbsorptionEmission,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::multiBandZoneAbsorptionEmission::
multiBandZoneAbsorptionEmission
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    absorptionEmissionModel(dict, mesh),
    coeffsDict_(dict.subDict(typeName + "Coeffs")),
    absorptivity_(),
    emissivity_(),
    refractiveIndex_(),
    zoneAbsorptivity_(),
    zoneEmissivity_(),
    zoneRefractiveIndex_(),
    zoneIDs_()
{
    nBands_ = dict.topDict().get<label>("nBands");
    setAbsorptionEmission(coeffsDict_, mesh);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::radiation::multiBandZoneAbsorptionEmission::
~multiBandZoneAbsorptionEmission()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
//dw::Add
void Foam::radiation::multiBandZoneAbsorptionEmission::read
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

void Foam::radiation::multiBandZoneAbsorptionEmission::
setAbsorptionEmission
(
    const dictionary& dict,
    const fvMesh& mesh
)
{
    read
    (
        "absorptivity",
        dict.lookupEntry("absorptivity", keyType::LITERAL), 
        absorptivity_
    );

    read
    (
        "emissivity",
        dict.lookupEntry("emissivity", keyType::LITERAL), 
        emissivity_
    );

    read
    (
        "n",
        dict.lookupEntry("n", keyType::LITERAL), 
        refractiveIndex_
    );

    if(dict.findDict("zones"))
    {
        const dictionary& zoneDict = dict.subDict("zones");
        const dictionary& aDict = zoneDict.subDict("absorptivity");
        const dictionary& eDict = zoneDict.subDict("emissivity");
        const dictionary& nDict = zoneDict.subDict("n");

        label zoneNum = aDict.size();

        if(eDict.size() != zoneNum)
        {
            FatalErrorInFunction
                << "Zone number in  entry: absorptivity is " << zoneNum << endl
                << "But Zone number in entry: emissivity is " << eDict.size()
                << exit(FatalError);
        }

        if(nDict.size() != zoneNum)
        {
            FatalErrorInFunction
                << "Zone number in  entry: absorptivity is " << zoneNum << endl
                << "But Zone number in entry: n is " << nDict.size()
                << exit(FatalError);
        }

        zoneAbsorptivity_.resize(zoneNum);
        zoneEmissivity_.resize(zoneNum);
        zoneRefractiveIndex_.resize(zoneNum);
        zoneIDs_.resize(zoneNum, -1);

        zoneNum = 0;
        for(const entry& dEntry: aDict)
        {            
            label zoneID = mesh.cellZones().findZoneID(dEntry.keyword());
            if (zoneID == -1)
            {
                FatalErrorInFunction
                    << "Cannot find cellZone " << dEntry.keyword() << endl
                    << "Valid cellZones are " << mesh.cellZones().names()
                    << abort(FatalError);
            }

            zoneIDs_[zoneNum] = zoneID;

            word message("Absorptivity in cellZone: " + dEntry.keyword());

            read(message, dEntry, zoneAbsorptivity_[zoneNum++]);
        }

        zoneNum = 0;
        for(const entry& dEntry: eDict)
        {            
            label zoneID = mesh.cellZones().findZoneID(dEntry.keyword());
            if (zoneID == -1)
            {
                FatalErrorInFunction
                    << "Cannot find cellZone " << dEntry.keyword() << endl
                    << "Valid cellZones are " << mesh.cellZones().names()
                    << abort(FatalError);
            }

            word message("Emissivity in cellZone: " + dEntry.keyword());

            read(message, dEntry, zoneEmissivity_[zoneNum++]);
        }
        
        zoneNum = 0;
        for(const entry& dEntry: nDict)
        {            
            label zoneID = mesh.cellZones().findZoneID(dEntry.keyword());
            if (zoneID == -1)
            {
                FatalErrorInFunction
                    << "Cannot find cellZone " << dEntry.keyword() << endl
                    << "Valid cellZones are " << mesh.cellZones().names()
                    << abort(FatalError);
            }

            word message("Refractive index in cellZone: " + dEntry.keyword());

            read(message, dEntry,  zoneRefractiveIndex_[zoneNum++]);
        }
    }
}

// const Foam::vector2D&
// Foam::radiation::multiBandZoneAbsorptionEmission::bands(const label n) const
// {
//     return bands_[n];
// }
//dw::End

Foam::tmp<Foam::volScalarField>
Foam::radiation::multiBandZoneAbsorptionEmission::aCont
(
    const label bandI
) const
{
    auto ta = volScalarField::New
    (
        "a",
        IOobject::NO_REGISTER,
        mesh(),
        dimensionedScalar("a", dimless/dimLength, absorptivity_[bandI])
    );
    scalarField& a = ta.ref().primitiveFieldRef();

    forAll(zoneIDs_, i)
    {
        const cellZone& zn = mesh().cellZones()[zoneIDs_[i]];

        UIndirectList<scalar>(a, zn) = zoneAbsorptivity_[i][bandI];
    }

    return ta;
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::multiBandZoneAbsorptionEmission::eCont
(
    const label bandI
) const
{
    auto te = volScalarField::New
    (
        "e",
        IOobject::NO_REGISTER,
        mesh(),
        dimensionedScalar("e", dimless/dimLength, emissivity_[bandI])
    );
    scalarField& e = te.ref().primitiveFieldRef();

    forAll(zoneIDs_, i)
    {
        const cellZone& zn = mesh().cellZones()[zoneIDs_[i]];

        UIndirectList<scalar>(e, zn) = zoneEmissivity_[i][bandI];
    }

    return te;
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::multiBandZoneAbsorptionEmission::ECont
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
Foam::radiation::multiBandZoneAbsorptionEmission::n
(
    const label bandI
) const
{
    auto tn = volScalarField::New
    (
        "refractiveIndex",
        IOobject::NO_REGISTER,
        mesh(),
        dimensionedScalar(dimless, refractiveIndex_[bandI])
    );
    scalarField& n = tn.ref().primitiveFieldRef();

    forAll(zoneIDs_, i)
    {
        const cellZone& zn = mesh().cellZones()[zoneIDs_[i]];

        UIndirectList<scalar>(n, zn) = zoneRefractiveIndex_[i][bandI];
    }

    return tn;
}
// ************************************************************************* //
