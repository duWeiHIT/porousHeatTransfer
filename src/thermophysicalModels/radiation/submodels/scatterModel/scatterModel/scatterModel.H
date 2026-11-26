/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2015 OpenFOAM Foundation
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

Class
    Foam::radiation::scatterModel

Description
    Base class for radiation scattering

\*---------------------------------------------------------------------------*/

#ifndef scatterModel_H
#define scatterModel_H

#include "IOdictionary.H"                   /*IO字典类头文件*/
#include "autoPtr.H"                        /*自动指针类头文件*/
#include "runTimeSelectionTables.H"         /*运行时选择表头文件*/
#include "volFields.H"                      /*体积场类头文件*/
#include "scatterFunction.H"                /*散射相函数头文件*/

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace radiation
{

/*---------------------------------------------------------------------------*\
                        Class scatterModel Declaration
\*---------------------------------------------------------------------------*/

class scatterModel
{

protected:

    // Protected data
        const dictionary dict_;

        //- Reference to the fvMesh
        const fvMesh& mesh_;

        //- Number of wavelength bands
        label nBands_;

public:

    //- Runtime type information
    TypeName("scatterModel");

    // Declare runtime constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            scatterModel,
            dictionary,
            (
                const dictionary& dict,
                const fvMesh& mesh
            ),
            (dict, mesh)
        );


    // Constructors

        //- Construct from components
        scatterModel(const dictionary& dict, const fvMesh& mesh);


    // Selector

        static autoPtr<scatterModel> New
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


       //- Destructor
       virtual ~scatterModel() = default;

       // Member Functions

        //- Return scatter coefficient
        virtual tmp<volScalarField> sigmaEff(label bandI = 0) const = 0;

        //- Return linear coefficient part of phase function
        virtual tmp<volScalarField> A(label lambdaI = 0) const = 0;
        
        //- Return scatter phase function according to 
        // the angle between incident and outside direction in each band
        virtual tmp<volScalarField> phaseFunction(scalar cosZeta, label lambdaI = 0) const = 0;

        //- Return scatter phase function
        virtual tmp<volScalarField> phaseFunction
        (
            scalar thetaIn, 
            scalar phiIn, 
            scalar thetaOut, 
            scalar phiOut, 
            label lambdaI = 0
        ) const;

        virtual tmp<volScalarField> f(label lambdaI = 0) const;
        
        //- Update the scatter coefficient
        virtual void correct(PtrList<volScalarField>& sigmaLambda);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace radiation
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
