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

#include "constantScatter.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(constantScatter, 0);

        addToRunTimeSelectionTable
        (
            scatterModel,
            constantScatter,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::constantScatter::constantScatter
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    scatterModel(dict, mesh),
    coeffsDict_(dict.subDict(typeName + "Coeffs")),
    sigma_("sigma", dimless/dimLength, coeffsDict_),
    scatterFunction_(scatterFunction::New(coeffsDict_.subDict("phaseFunction"), mesh))
{
    setScatterCoeffs(coeffsDict_, mesh);
}

void Foam::radiation::constantScatter::setScatterCoeffs
(
    const dictionary& dict,
    const fvMesh& mesh
)
{
    if(dict.findDict("zones"))
    {
        const dictionary& zoneDict = dict.subDict("zones");

        const dictionary& sigmaDict = zoneDict.subDict("sigma");
        const dictionary& FDict = zoneDict.subDict("phaseFunction");

        label zoneNum = sigmaDict.size();

        if(FDict.size() != zoneNum)
        {
            FatalErrorInFunction
                << "Zone number in  entry: sigma is " << zoneNum << endl
                << "But Zone number in entry: phaseFunction is " << FDict.size()
                << exit(FatalError);
        }

        zoneSigmas_.resize(zoneNum, 0.0);
        zoneScatterFunctions_.resize(zoneNum);
        zoneIDs_.setSize(zoneNum, -1);

        zoneNum = 0;
        for(const entry& dEntry: sigmaDict)
        {            
            label zoneID = mesh.cellZones().findZoneID(dEntry.keyword());
            if (zoneID == -1)
            {
                FatalErrorInFunction
                    << "Cannot find cellZone " << dEntry.keyword() << endl
                    << "Valid cellZones are " << mesh.cellZones().names()
                    << abort(FatalError);
            }
            
            zoneSigmas_[zoneNum] = dEntry.get<scalar>();
            zoneIDs_[zoneNum++] = zoneID;
        }

        zoneNum = 0;
        for(const entry& dEntry: FDict)
        {   
            label zoneID = mesh.cellZones().findZoneID(dEntry.keyword());
            if (zoneID == -1)
            {
                FatalErrorInFunction
                    << "Cannot find cellZone " << dEntry.keyword() << endl
                    << "Valid cellZones are " << mesh.cellZones().names()
                    << abort(FatalError);
            }

            if(!dEntry.isDict())
            {
                FatalErrorInFunction
                <<"Entry: "<<dEntry.keyword()<<" is not a dictionary"
                << abort(FatalError);
            }

            zoneScatterFunctions_.set
            (
                zoneNum++,
                scatterFunction::New(dEntry.dict(), mesh)
            );
        }
    }
}
//dw::End

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
Foam::tmp<Foam::volScalarField>
Foam::radiation::constantScatter::A(label lambdaI) const
{
    auto tA0 = volScalarField::New
    (
        "A0",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimless, scatterFunction_->a())
    );

    scalarField& A0 = tA0.ref().primitiveFieldRef();

    forAll(zoneIDs_,i)
    {
        const cellZone& zn = mesh_.cellZones()[zoneIDs_[i]];
        //- covered the exist value
        UIndirectList<scalar>(A0, zn) = zoneScatterFunctions_[i].a();
    }

    return tA0;
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::constantScatter::sigmaEff(label lambdaI) const
{
    auto tsigma = volScalarField::New
    (
        "sigma",
        IOobject::NO_REGISTER,
        mesh_,
        sigma_
    );
    scalarField& sigma = tsigma.ref().primitiveFieldRef();
    
    forAll(zoneIDs_, i)
    {
        const cellZone& zn = mesh_.cellZones()[zoneIDs_[i]];
        UIndirectList<scalar>(sigma, zn) = zoneSigmas_[i];
    }

    return tsigma;
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::constantScatter::
phaseFunction(scalar cosZeta, label lambdaI) const
{
    auto tPHI = volScalarField::New
    (
        "PHI",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar(dimless, scatterFunction_->phaseFunction(cosZeta))
    );

    scalarField& PHI = tPHI.ref().primitiveFieldRef();

    forAll(zoneIDs_, i)
    {
        const cellZone& zn = mesh_.cellZones()[zoneIDs_[i]];
        UIndirectList<scalar>(PHI, zn) = zoneScatterFunctions_[i].phaseFunction(cosZeta);
    }

    return tPHI;
}
// ************************************************************************* //
