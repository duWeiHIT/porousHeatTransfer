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

Class
    Foam::radiation::P1

Group
    grpRadiationModels

Description
    Works well for combustion applications where optical thickness, tau is
    large, i.e. tau = a*L > 3 (L = distance between objects)

    Assumes
     - all surfaces are diffuse
     - tends to over predict radiative fluxes from sources/sinks
       *** SOURCES NOT CURRENTLY INCLUDED ***

SourceFiles
    P1.C

\*---------------------------------------------------------------------------*/

#ifndef radiation_P1_H
#define radiation_P1_H

#include "radiationModel.H"
#include "volFields.H"

//dw::Add
#include "blackBodyEmission.H"              /*黑体辐射发射模型类头文件*/
//dw::End
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace radiation
{

/*---------------------------------------------------------------------------*\
                           Class P1 Declaration
\*---------------------------------------------------------------------------*/

class P1
:
    public radiationModel
{
   
public:
        static const word incidentRadiationPrefix;

private:
     // Private data
         //- total Incident radiation  [W/m2]
        volScalarField G_;
        //- Total radiative heat flux [W/m2]
        volScalarField qr_;

        //- Incident radiative heat flux at BC [W/m2]
        volScalarField qin_;

        //- Absorption coefficient
        volScalarField a_;

        //- Emission contribution
        volScalarField E_;

        //- Incident radiation in given wavelengths [W/m2]
        //dw::Modify and Add
        
        //- Black body radiation emission model for fluid
        blackBodyEmission blackBody_;

        //- Black body radiation emission model for solid
        autoPtr<blackBodyEmission> solidBlackBodyPtr_;

        //- Incident radiation in given wavelengths band [W/m2]
        PtrList<volScalarField> GLambda_;
        
        // Private Member Functions
        void initialise();

        //dw::End


        //- No copy construct
        P1(const P1&) = delete;

        //- No copy assignment
        void operator=(const P1&) = delete;


public:

    //- Runtime type information
    TypeName("P1");


    // Constructors

        //- Construct from components
        P1(const volScalarField& T);

        //- Construct from components
        P1(const dictionary& dict, const volScalarField& T);


    //- Destructor
    virtual ~P1() = default;


    // Member functions

        // Edit

            

            //dw::Add
            //- Set the lambda ID for the given band name
            void setLambdaId(const word& name, label& lambdaId) const;
            //dw::End

            //- Solve radiation equation(s)
            void calculate();

            //- Read radiation properties dictionary
            bool read();

        //dw::Add
            //- Const access to black body for solid
            const blackBodyEmission& solidBlackBody() const;

            //- Const access to black body
            const blackBodyEmission& blackBody() const;

            //dw::Add
            
            //- Temperature source term for phase i
            virtual tmp<fvScalarMatrix> phaseST
            (
                volScalarField& T,
                const label phaseI
            ) const;
            
            //- Energy source term for phase i
            virtual tmp<fvScalarMatrix> phaseSh
            (
                const basicThermo& thermo,
                volScalarField& he,
                const label phaseI
            ) const;
        //dw::End

        // Access

            //- Source term component (for power of T^4)
            virtual tmp<volScalarField> Rp() const;

            //- Source term component (constant)
            virtual tmp<volScalarField::Internal> Ru() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace radiation
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
