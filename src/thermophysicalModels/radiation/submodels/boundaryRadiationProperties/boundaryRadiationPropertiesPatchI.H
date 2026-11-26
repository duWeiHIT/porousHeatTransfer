
/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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

//dw::Add
inline Foam::tmp<Foam::scalarField> 
Foam::radiation::boundaryRadiationPropertiesPatch::n
(
    const label bandI,
    const scalarField* T
) const
{
    tmp<scalarField> tn
    (
        new scalarField(pp_.size(), One)
    );
    scalarField& n = tn.ref();

    if(refractiveIndexFunc_.set(bandI))
    {
        if(T)
        {
            forAll(n, i)
            {
                n[i] = refractiveIndexFunc_[bandI].value((*T)[i]);
            }
        }
        else
        {
            forAll(n, i)
            {
                n[i] = refractiveIndexFunc_[bandI].value(300.0); //- Default temperature
            }
        }
    }

    return tn;
}

inline Foam::scalar Foam::radiation::boundaryRadiationPropertiesPatch::n
(
    const label bandI,
    const scalar T
) const
{
    if(refractiveIndexFunc_.set(bandI))
    {
        return refractiveIndexFunc_[bandI].value(T);
    }

    return 1.0;
}

inline Foam::tmp<Foam::scalarField> 
Foam::radiation::boundaryRadiationPropertiesPatch::nNbr
(
    const label bandI,
    const scalarField* T
) const
{
    tmp<scalarField> tn
    (
        new scalarField(pp_.size(), One)
    );
    scalarField& n = tn.ref();

    if(refractiveIndexNbrFunc_.set(bandI))
    {
        if(T)
        {
            forAll(n, i)
            {
                n[i] = refractiveIndexNbrFunc_[bandI].value((*T)[i]);
            }
        }
        else
        {
            forAll(n, i)
            {
                n[i] = refractiveIndexNbrFunc_[bandI].value(300.0); //- Default temperature
            }
        }
    }

    return tn;
}

inline Foam::scalar 
Foam::radiation::boundaryRadiationPropertiesPatch::nNbr
(
    const label bandI,
    const scalar T
) const
{
    if(refractiveIndexNbrFunc_.set(bandI))
    {
        return refractiveIndexNbrFunc_[bandI].value(T);
    }

    return 1.0;
}

inline Foam::tmp<Foam::scalarField> 
Foam::radiation::boundaryRadiationPropertiesPatch::k
(
    const label bandI,
    const scalarField* T
) const
{
    tmp<scalarField> tn
    (
        new scalarField(pp_.size(), Zero)
    );
    scalarField& n = tn.ref();

    if(absorptiveIndexFunc_.set(bandI))
    {
        if(T)
        {
            forAll(n, i)
            {
                n[i] = absorptiveIndexFunc_[bandI].value((*T)[i]);
            }
        }
        else
        {
            forAll(n, i)
            {
                n[i] = absorptiveIndexFunc_[bandI].value(300.0); //- Default temperature
            }
        }
    }

    return tn;
}

inline Foam::scalar Foam::radiation::boundaryRadiationPropertiesPatch::k
(
    const label bandI,
    const scalar T
) const
{
    if(absorptiveIndexFunc_.set(bandI))
    {
        return absorptiveIndexFunc_[bandI].value(T);
    }

    return 0.0;
}

inline Foam::tmp<Foam::scalarField> 
Foam::radiation::boundaryRadiationPropertiesPatch::kNbr
(
    const label bandI,
    const scalarField* T
) const
{
    tmp<scalarField> tn
    (
        new scalarField(pp_.size(), Zero)
    );
    scalarField& n = tn.ref();

    if(absorptiveIndexNbrFunc_.set(bandI))
    {
        if(T)
        {
            forAll(n, i)
            {
                n[i] = absorptiveIndexNbrFunc_[bandI].value((*T)[i]);
            }
        }
        else
        {
            forAll(n, i)
            {
                n[i] = absorptiveIndexNbrFunc_[bandI].value(300.0); //- Default temperature
            }
        }
    }

    return tn;
}

inline Foam::scalar 
Foam::radiation::boundaryRadiationPropertiesPatch::kNbr
(
    const label bandI,
    const scalar T
) const
{
    if(absorptiveIndexNbrFunc_.set(bandI))
    {
        return absorptiveIndexNbrFunc_[bandI].value(T);
    }

    return 0.0;
}

