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

#include "binaryAbsorptionEmission.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(binaryAbsorptionEmission, 0);

        addToRunTimeSelectionTable
        (
            absorptionEmissionModel,
            binaryAbsorptionEmission,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::binaryAbsorptionEmission::binaryAbsorptionEmission
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    absorptionEmissionModel(dict, mesh),
    coeffsDict_(dict.optionalSubDict(typeName + "Coeffs")),
    model1_
    (
        absorptionEmissionModel::New(dict.optionalSubDict(typeName + "Coeffs").subDict("model1"), mesh)
    ),
    model2_
    (
        absorptionEmissionModel::New(dict.optionalSubDict(typeName + "Coeffs").subDict("model2"), mesh)
    )
{
    //- Check
    if(model1_->isGrey() != model2_->isGrey())
    {
        FatalErrorInFunction
        <<" the two absorptionEmissionModels have different band number"<<nl
        <<" the band number of model:"<<model1_->type()<<" is "<<model1_->nBands()<<nl
        <<" but the band number of model: "<<model2_->type()<<" is "<<model2_->nBands()
        <<nl<< abort(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::radiation::binaryAbsorptionEmission::~binaryAbsorptionEmission()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// const Foam::vector2D& 
// Foam::radiation::binaryAbsorptionEmission::bands(const label n) const
// {
//     return model1_->bands(n);
// }

Foam::tmp<Foam::volScalarField>
Foam::radiation::binaryAbsorptionEmission::aCont(const label bandI) const
{
    return model1_->aCont(bandI) + model2_->aCont(bandI);
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::binaryAbsorptionEmission::aDisp(const label bandI) const
{
    return model1_->aDisp(bandI) + model2_->aDisp(bandI);
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::binaryAbsorptionEmission::eCont(const label bandI) const
{
    return model1_->eCont(bandI) + model2_->eCont(bandI);
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::binaryAbsorptionEmission::eDisp(const label bandI) const
{
    return model1_->eDisp(bandI) + model2_->eDisp(bandI);
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::binaryAbsorptionEmission::ECont(const label bandI) const
{
    return model1_->ECont(bandI) + model2_->ECont(bandI);
}


Foam::tmp<Foam::volScalarField>
Foam::radiation::binaryAbsorptionEmission::EDisp(const label bandI) const
{
    return model1_->EDisp(bandI) + model2_->EDisp(bandI);
}

Foam::tmp<Foam::volScalarField>
Foam::radiation::binaryAbsorptionEmission::n(const label bandI) const
{
    return model1_->n(bandI);
}

bool Foam::radiation::binaryAbsorptionEmission::isGrey() const
{
    return model1_->isGrey();
}


void Foam::radiation::binaryAbsorptionEmission::correct
(
    PtrList<volScalarField>& aLambda
)
{
    if(this->absorpPhaseLTNE_)
    {
        word name = aLambda[0].name();

        if(IOobject::group(name) == "solid")
        {
            forAll(aLambda,bandI)
            {
                aLambda[bandI] = model2_->a(bandI);
            }
        }
        else
        {
            forAll(aLambda,bandI)
            {
                aLambda[bandI] = model1_->a(bandI);
            }
        }
    }
    else
    {
        forAll(aLambda,bandI)
        {
            aLambda[bandI] = this->a(bandI);
        }
    }
}


//dw::Add
const Foam::radiation::absorptionEmissionModel&
Foam::radiation::binaryAbsorptionEmission::model1() const
{
    return *model1_;
}

const Foam::radiation::absorptionEmissionModel&
Foam::radiation::binaryAbsorptionEmission::model2() const
{
    return *model2_;
}
//dw::End
// ************************************************************************* //
