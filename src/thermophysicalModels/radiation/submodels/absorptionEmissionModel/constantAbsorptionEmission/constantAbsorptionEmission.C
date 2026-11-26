/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

#include "constantAbsorptionEmission.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(constantAbsorptionEmission, 0);

        addToRunTimeSelectionTable
        (
            absorptionEmissionModel,
            constantAbsorptionEmission,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::constantAbsorptionEmission::constantAbsorptionEmission
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    absorptionEmissionModel(dict, mesh),
    coeffsDict_(dict.optionalSubDict(typeName + "Coeffs")),
    a_("absorptivity", dimless/dimLength, coeffsDict_),
    e_("emissivity", dimless/dimLength, coeffsDict_),
    E_("E",dimPower/dimVol, coeffsDict_),
    refractiveIndex_("n", dimless, coeffsDict_.getOrDefault<scalar>("n", 1.0)),
    zoneAbsorptivity_(),
    zoneEmissivity_(),
    zoneRefractiveIndex_(),
    zoneIDs_(),
    aFilm_(nullptr),
    EFilm_(nullptr)
{
    setAbsorptionEmission(coeffsDict_, mesh);

    const volScalarField* aFilm 
    = mesh.cfindObject<volScalarField>
    (
        IOobject::scopedName("radiation", "aFilm")
    );

    const volScalarField* EFilm 
    = mesh.cfindObject<volScalarField>
    (
        IOobject::scopedName("radiation", "EFilm")
    );

    if(aFilm)
    {
        aFilm_.cref(aFilm);
    }

    if(EFilm)
    {
        EFilm_.cref(EFilm);
    }
}

//dw::Add
void Foam::radiation::constantAbsorptionEmission::
setAbsorptionEmission
(
    const dictionary& dict,
    const fvMesh& mesh
)
{
    if(dict.findDict("zones"))
    {
        const dictionary& zoneDict = dict.subDict("zones");

        const dictionary& aDict = zoneDict.subDict("absorptivity");
        const dictionary& eDict = zoneDict.subDict("emissivity");
        const dictionary& nDict = zoneDict.subOrEmptyDict("n");

        label zoneNum = aDict.size();

        if(eDict.size() != zoneNum)
        {
            FatalErrorInFunction
                << "Zone number in  entry: absorptivity is " << zoneNum << endl
                << "But Zone number in entry: emissivity is " << eDict.size()
                << exit(FatalError);
        }

        zoneAbsorptivity_.resize(zoneNum, 0.0);
        zoneEmissivity_.resize(zoneNum, 0.0);
        zoneRefractiveIndex_.resize(zoneNum, 1.0);
        zoneIDs_.setSize(zoneNum, -1);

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
            
            zoneAbsorptivity_[zoneNum] = dEntry.get<scalar>();
            zoneIDs_[zoneNum++] = zoneID;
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

            zoneEmissivity_[zoneNum++] = dEntry.get<scalar>();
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

            zoneRefractiveIndex_[zoneNum++] = dEntry.get<scalar>();
        }
    }
}
//dw::End
// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::radiation::constantAbsorptionEmission::aCont(const label bandI) const
{
    auto ta = volScalarField::New
    (
        "a",
        IOobject::NO_REGISTER,
        mesh_,
        a_
    );

    scalarField& a = ta.ref().primitiveFieldRef();

    forAll(zoneIDs_,i)
    {
        const cellZone& zn = mesh().cellZones()[zoneIDs_[i]];
        //- covered the exist value
        UIndirectList<scalar>(a, zn) = zoneAbsorptivity_[i];
    }

    if(aFilm_.good())
    {
        a -= aFilm_->field();
    }

    return ta;
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::constantAbsorptionEmission::aDisp(const label bandI) const
{
    auto ta = volScalarField::New
    (
        "aDisp",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimless/dimLength, Zero)
    );

    if(aFilm_.good())
    {
        ta.ref() += aFilm_.cref();
    }

    return ta;
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::constantAbsorptionEmission::eCont(const label bandI) const
{
    auto te = volScalarField::New
    (
        "e",
        IOobject::NO_REGISTER,
        mesh_,
        e_
    );

    scalarField& e = te.ref().primitiveFieldRef();
 
    forAll(zoneIDs_,i)
    {
        const cellZone& zn = mesh().cellZones()[zoneIDs_[i]];
        //- covered the exist value
        UIndirectList<scalar>(e, zn) = zoneEmissivity_[i];
    }

    return te;
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::constantAbsorptionEmission::ECont(const label bandI) const
{
    auto tE = volScalarField::New
    (
        "E",
        IOobject::NO_REGISTER,
        mesh_,
        E_
    );

    return tE;
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::constantAbsorptionEmission::EDisp(const label bandI) const
{
    auto tE = volScalarField::New
    (
        "EDisp",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimMass/dimLength/pow3(dimTime), Zero)
    );

    if(EFilm_.good())
    {
        tE.ref() += EFilm_.cref();
    }

    return tE;
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::constantAbsorptionEmission::n(const label bandI) const
{
    auto tn = volScalarField::New
    (
        "refractiveIndex",
        IOobject::NO_REGISTER,
        mesh_,
        refractiveIndex_
    );

    scalarField& n = tn.ref().primitiveFieldRef();

    forAll(zoneIDs_, i)
    {
        const cellZone& zn = mesh().cellZones()[zoneIDs_[i]];
        //- covered the exist value
        UIndirectList<scalar>(n, zn) = zoneRefractiveIndex_[i];
    }

    return tn;
}
// ************************************************************************* //
