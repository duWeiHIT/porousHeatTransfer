/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2018 OpenCFD Ltd.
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
    Foam::cyclicFixedTemperatureFvPatchScalarField

Group
    grpGenericBoundaryConditions grpCoupledBoundaryConditions

Description
    This boundary condition maps the value at a set of cells or patch faces
    back to *this.

    The sample mode is set by the underlying mapping engine, provided by the
    mappedPatchBase class.

Usage
    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            cyclicFixedTemperatureFvPatchScalarField;
        value           uniform 0;
    }
    \endverbatim

Note

See also

SourceFiles
    cyclicFixedTemperatureFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef cyclicFixedTemperatureFvPatchScalarField_H
#define cyclicFixedTemperatureFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"
#include "cyclicFvPatch.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class cyclicFixedTemperatureFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class cyclicFixedTemperatureFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{

        //- Local reference cast into the cyclic patch
        const cyclicFvPatch& cyclicPatch_;

public:

    //- Runtime type information
    TypeName("cyclicFixedTemperature");


    // Constructors

        //- Construct from patch and internal field
        cyclicFixedTemperatureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        cyclicFixedTemperatureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given cyclicFixedTemperatureFvPatchScalarField
        //  onto a new patch
        cyclicFixedTemperatureFvPatchScalarField
        (
            const cyclicFixedTemperatureFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        cyclicFixedTemperatureFvPatchScalarField
        (
            const cyclicFixedTemperatureFvPatchScalarField&
        );

        //- Construct as copy setting internal field reference
        cyclicFixedTemperatureFvPatchScalarField
        (
            const cyclicFixedTemperatureFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Return a clone
        virtual tmp<fvPatchField<scalar>> clone() const
        {
            return fvPatchField<scalar>::Clone(*this);
        }

        //- Clone with an internal field reference
        virtual tmp<fvPatchField<scalar>> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return fvPatchField<scalar>::Clone(*this, iF);
        }

        //- Return local reference cast into the cyclic patch
        const cyclicFvPatch& cyclicPatch() const
        {
            return cyclicPatch_;
        }
    // Member functions

        // Evaluation functions

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Return neighbour field
        virtual tmp<scalarField> patchNeighbourField() const;

        //- Return neighbour coupled internal cell data
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
