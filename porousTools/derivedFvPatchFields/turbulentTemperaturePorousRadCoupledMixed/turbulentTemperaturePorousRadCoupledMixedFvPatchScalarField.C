/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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

#include "turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "mappedPatchBase.H"
#include "basicThermo.H"
#include "fvMatrices.H"
#include "mappedPatchFieldBase.H"

// * * * * * * * * * * * * *Static Data Members * * * * * * * * * * * * * * * * * //


const Foam::Enum
<
    Foam::compressible::
    turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::regionType
>
Foam::compressible::
turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::regionTypeNames_
{
    { regionType::mtPorousFluid, "porousFluid" },
    { regionType::mtPorousSolid, "porousSolid" },
    { regionType::mtSolid, "solid" },
};


namespace Foam
{
namespace compressible
{
// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

volScalarField&
turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::getOrCreateField
(
    const word& fieldName
) const
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();

    auto* ptr = mesh.getObjectPtr<volScalarField>(fieldName);

    if (!ptr)
    {
        ptr = new volScalarField
        (
            IOobject
            (
                fieldName,
                mesh.time().timeName(),
                mesh.thisDb(),
                IOobject::NO_READ,
                IOobject::AUTO_WRITE,
                IOobject::REGISTER
            ),
            mesh,
            dimensionedScalar(dimless, Zero)
        );
        regIOobject::store(ptr);
    }

    return *ptr;
}


void turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::storeHTCFields
(
    const word& prefix,
    const scalarField& q,
    const scalarField& htc
)
const
{
    volScalarField& qBC =
        getOrCreateField(prefix + "_qBC");
    qBC.boundaryFieldRef()[patch().index()] = q;

    volScalarField& htcBC =
        getOrCreateField(prefix + "_htcBC");
    htcBC.boundaryFieldRef()[patch().index()] = htc;
}

bool turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::writeFile()
{
    if (!verbose_ || (logInterval_ <= 0))
    {
        return false;
    }

    const auto& time = patch().boundaryMesh().mesh().time();

    const scalar t = time.timeOutputValue();
    const scalar ts = time.startTime().value();
    const scalar deltaT = time.deltaTValue();

    const label executionIndex = label
    (
        (
            (t - ts)
          + 0.5*deltaT
        )
        /logInterval_
    );

    bool write = false;
    if (executionIndex > executionIndex_)
    {
        executionIndex_ = executionIndex;
        write = true;
    }

    return write;
}

void turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::writeFileHeader
(
    Ostream& os
)
{
    writeCommented(os, "Time");
    writeTabbed(os, "Q_[W]");
    writeTabbed(os, "q_[W/m^2]");
    writeTabbed(os, "HTCavg_[W/m^2/K]");
    writeTabbed(os, "TpMin_[K]");
    writeTabbed(os, "TpMax_[K]");
    writeTabbed(os, "TpAvg_[K]");
    writeTabbed(os, "TpNbrMin_[K]");
    writeTabbed(os, "TpNbrMax_[K]");
    writeTabbed(os, "TpNbrAvg_[K]");

    os  << endl;

    writtenHeader_ = true;
    updateHeader_ = false;
}



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::
turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    temperatureCoupledBase(patch()),  // default method (fluidThermo)
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(p, iF),
        *this
    ),
    functionObjects::writeFile
    (
        db(),
        "turbulentTemperatureRadCoupledMixed",
        "undefined",
        false
    ),
    region_(regionType::mtPorousSolid),
    samplePorousRegion_(word::null),
    TnbrName_("undefined-Tnbr"),
    qrNbrName_("undefined-qrNbr"),
    qrName_("undefined-qr"),
    logInterval_(-1),
    executionIndex_(0),
    verbose_(false),
    prefix_()
{
    this->refValue() = 0.0;
    this->refGrad() = 0.0;
    this->valueFraction() = 1.0;
    this->source() = 0.0;
}


turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::
turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
(
    const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField& psf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(psf, p, iF, mapper),
    temperatureCoupledBase(patch(), psf),
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(p, iF),
        *this,
        psf
    ),
    functionObjects::writeFile(psf),
    region_(psf.region_),
    TnbrName_(psf.TnbrName_),
    qrNbrName_(psf.qrNbrName_),
    qrName_(psf.qrName_),
    logInterval_(psf.logInterval_),
    executionIndex_(psf.executionIndex_),
    verbose_(psf.verbose_),
    prefix_(psf.prefix_)
{}


turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::
turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF),
    temperatureCoupledBase(patch(), dict),
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(p, iF),
        *this,
        dict
    ),
    functionObjects::writeFile
    (
        db(),
        "turbulentTemperaturePorousRadCoupledMixed",
        patch().name(),
        false
    ),
    region_(regionTypeNames_.get("regionType", dict)),
    samplePorousRegion_(word::null),
    TnbrName_(dict.getOrDefault<word>("Tnbr", "T")),
    qrNbrName_(dict.getOrDefault<word>("qrNbr", "none")),
    qrName_(dict.getOrDefault<word>("qr", "none")),
    logInterval_(dict.getOrDefault<scalar>("logInterval", -1)),
    executionIndex_(0),
    verbose_(dict.getOrDefault<bool>("verbose", false)),
    prefix_(dict.getOrDefault<word>("prefix", "multiWorld"))
{
    if (!isA<mappedPatchBase>(this->patch().patch()))
    {
        FatalErrorInFunction
            << "' not type '" << mappedPatchBase::typeName << "'"
            << "\n    for patch " << p.name()
            << " of field " << internalField().name()
            << " in file " << internalField().objectPath()
            << exit(FatalError);
    }

    this->readValueEntry(dict, IOobjectOption::MUST_READ);

    if (this->readMixedEntries(dict))
    {
        // Full restart
    }
    else
    {
        // Start from user entered data. Assume fixedValue.
        refValue() = *this;
        refGrad() = Zero;
        valueFraction() = 1.0;
    }

    // bool boolVal(false);
    // if (dict.readIfPresent("useImplicit", boolVal))
    // {
    //     this->useImplicit(boolVal);
    // }
    this->useImplicit(false);
    if (dict.found("source"))
    {
        source() = scalarField("source", dict, p.size());
    }
    else
    {
        source() = 0.0;
    }
    writeFile::read(dict);

    if(region_ != mtPorousSolid)
    {
        samplePorousRegion_ = dict.get<word>("samplePorousRegion");
    }
}


turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::
turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
(
    const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField& psf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(psf, iF),
    temperatureCoupledBase(patch(), psf),
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(patch(), iF),
        *this,
        psf
    ),
    functionObjects::writeFile(psf),
    region_(psf.region_),
    samplePorousRegion_(psf.samplePorousRegion_),
    TnbrName_(psf.TnbrName_),
    qrNbrName_(psf.qrNbrName_),
    qrName_(psf.qrName_),
    logInterval_(psf.logInterval_),
    executionIndex_(psf.executionIndex_),
    verbose_(psf.verbose_),
    prefix_(psf.prefix_)
{}


turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::
turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
(
    const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField& psf
)
:
    mixedFvPatchScalarField(psf),
    temperatureCoupledBase(patch(), psf),
    mappedPatchFieldBase<scalar>
    (
        mappedPatchFieldBase<scalar>::mapper(patch(), psf.internalField()),
        *this,
        psf
    ),
    functionObjects::writeFile(psf),
    region_(psf.region_),
    samplePorousRegion_(psf.samplePorousRegion_),
    TnbrName_(psf.TnbrName_),
    qrNbrName_(psf.qrNbrName_),
    qrName_(psf.qrName_),
    logInterval_(psf.logInterval_),
    executionIndex_(psf.executionIndex_),
    verbose_(psf.verbose_),
    prefix_(psf.prefix_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& mapper
)
{
    mixedFvPatchScalarField::autoMap(mapper);
    temperatureCoupledBase::autoMap(mapper);
}


void turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::rmap
(
    const fvPatchField<scalar>& ptf,
    const labelList& addr
)
{
    mixedFvPatchScalarField::rmap(ptf, addr);

    const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField& tiptf =
        refCast
        <
            const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
        >(ptf);

    temperatureCoupledBase::rmap(tiptf, addr);
}

const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::regionType& 
turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::region() const
{
    return region_;
}

void turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const polyMesh& mesh = patch().boundaryMesh().mesh();

    // Since we're inside initEvaluate/evaluate there might be processor
    // comms underway. Change the tag we use.
    int oldTag = UPstream::msgType();

    // Get the coupling information from the mappedPatchBase
    const mappedPatchBase& mpp =
        mappedPatchFieldBase<scalar>::mapper
        (
            patch(),
            this->internalField()
        );

    const polyMesh& nbrMesh = mpp.sampleMesh();
    const label samplePatchi = mpp.samplePolyPatch().index();
    const fvPatch& nbrPatch =
        refCast<const fvMesh>(nbrMesh).boundary()[samplePatchi];

    const scalarField Tc(patchInternalField());
    const scalarField& Tp = *this;

    const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField&
        nbrPatchField = refCast
            <const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField>
            (
                nbrPatch.lookupPatchField<volScalarField, scalar>(TnbrName_)
            );
    
    // Swap to obtain full local values of neighbour internal field
    scalarField TcNbr(nbrPatchField.patchInternalField());
    scalarField TpNbr(nbrPatchField);

    // Swap to obtain full local values of neighbour K*delta
    scalarField KDeltaNbr = nbrPatchField.kappa(TpNbr)*nbrPatch.deltaCoeffs();
    
    // Map to my side
    distribute(this->internalField().name() + "_value", TcNbr);
    distribute(this->internalField().name() + "_patchValue", TpNbr);
    distribute(this->internalField().name() + "_weights", KDeltaNbr);

    const scalarField kappaTp(kappa(Tp));
    const scalarField KDelta(kappaTp*patch().deltaCoeffs());

    scalarField qr(Tp.size(), 0.0);
    if (qrName_ != "none")
    {
        qr = patch().lookupPatchField<volScalarField, scalar>(qrName_);
    }

    scalarField qrNbr(Tp.size(), 0.0);
    if (qrNbrName_ != "none")
    {
        qrNbr = nbrPatch.lookupPatchField<volScalarField, scalar>(qrNbrName_);
        mpp.distribute(qrNbr);
    }

    if (region_ == mtSolid)
    {
        //I'm in solid side
        const word psTnbrName = IOobject::groupName(TnbrName_, "solid");
        const polyMesh& psMesh = 
            mesh.parent().lookupObject<polyMesh>(samplePorousRegion_);

        const volScalarField& psTNbr = 
            psMesh.lookupObject<volScalarField>
            (
                psTnbrName
            );
        
        const label psSamplePatchi = psMesh.boundaryMesh().findPatchID(nbrPatch.patch().name(), false);
        const fvPatch& psNbrPatch =
            refCast<const fvMesh>(psMesh).boundary()[psSamplePatchi];

        const fvPatchScalarField& psTpNbr = psTNbr.boundaryField()[psSamplePatchi];

        const mappedPatchBase& psMpp =
            mappedPatchFieldBase<scalar>::mapper
            (
                psNbrPatch,
                psTNbr.internalField()
            );
        
        scalarField psTcNbr = psTpNbr.patchInternalField();

        const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField&
            psNbrPatchField = refCast
            <const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField>
            (
                psTpNbr
            );

        scalarField psKDeltaNbr = (psNbrPatchField.kappa(psTpNbr))*psNbrPatch.deltaCoeffs();
        
        //-Map from porous solid side to porous fluid side
        psMpp.reverseDistribute(psTcNbr);
        psMpp.reverseDistribute(psKDeltaNbr);

        //- Map from porous fluid side to my side
        // mpp.distribute(psTcNbr);
        // mpp.distribute(psKDeltaNbr);
        distribute(this->internalField().name() + "_psValue", psTcNbr);
        distribute(this->internalField().name() + "_psWeights", psKDeltaNbr);

        // Tp is current BC temperature;
        // TcNbr: porous fluid/solid
        // psTcNbr: porous solid/fluid
        const scalarField c(TcNbr*KDeltaNbr + psTcNbr*psKDeltaNbr);

        const scalarField a(KDeltaNbr + psKDeltaNbr);
        const scalarField denominator(1.0/(a + KDelta));
        valueFraction() = a*denominator;
        refValue() = c/a;
        refGrad() = (qr + qrNbr)/kappa(Tp);
        
        source() = Zero;
        if (this->useImplicit())
        {
            scalarField TcNbr(nbrPatchField.patchInternalField());
            scalarField alphaDeltaNbr
            (
                nbrPatchField.alpha(TcNbr)*nbrPatch.deltaCoeffs()
            );

            mpp.distribute(alphaDeltaNbr);

            scalarField alphaDelta
            (
                alpha(*this)*patch().deltaCoeffs()
            );

            scalarField psTcNbr = psTpNbr.patchInternalField();
            scalarField psAlphaDeltaNbr
            (
                psNbrPatchField.alpha(psTcNbr)*psNbrPatch.deltaCoeffs()
            );
            psMpp.reverseDistribute(psAlphaDeltaNbr);
            mpp.distribute(psAlphaDeltaNbr);
            scalarField beta(alphaDelta + alphaDeltaNbr + psAlphaDeltaNbr);

            // valueFraction() = (alphaDeltaNbr + psAlphaDeltaNbr)/beta;


            const basicThermo* nbrThermo =
                nbrMesh.cfindObject<basicThermo>(basicThermo::dictName);

            const basicThermo* localThermo =
                mesh.cfindObject<basicThermo>(basicThermo::dictName);
            const word psThermoName = 
                IOobject::groupName(basicThermo::dictName, "solid");

            const basicThermo* psNbrThermo =
                psMesh.cfindObject<basicThermo>(psThermoName);
            
            const label patchi = patch().index();
            const scalarField& pp = localThermo->p().boundaryField()[patchi];
            scalarField ppNbr = nbrThermo->p().boundaryField()[samplePatchi];
            const scalarField& psppNbr = psNbrThermo->p().boundaryField()[psSamplePatchi];
            mpp.distribute(ppNbr);
            //-the pressure in porous solid is not used, so we needn't map
            const scalarField h1(localThermo->he(pp, Tp, patchi));
            const scalarField h2(nbrThermo->he(ppNbr, Tp, samplePatchi));
            const scalarField h3(psNbrThermo->he(psppNbr, Tp, psSamplePatchi));
            const scalarField rBeta(1.0/beta);
           
            const scalarField deltaH1(KDeltaNbr*denominator*(h2 - h1));
            const scalarField deltaH2(psKDeltaNbr*denominator*(h3 - h1));

            source() =
                alphaSfDelta()*
                (
                    deltaH1 + deltaH2
                    + (qr + qrNbr)*rBeta
                );           
        }

        if (verbose_)
        {
            // Calculate heat-transfer coeff based on the first definition
            const scalarField qField
            (
                kappaTp*snGrad()
            );

            // Calculate heat-transfer rate and heat flux
            const scalarField& magSf = patch().magSf();
            const scalar magSfTot = gSum(magSf);
            const scalar q = gSum(qField);
            const scalar Q = gSum(qField*magSf);

            const scalarField deltaT(TcNbr - Tp);
            scalarField htc(deltaT.size(), Zero);

            forAll(deltaT, i)
            {
                if (mag(deltaT[i]) > SMALL)
                {
                    htc[i] = qField[i]/deltaT[i];
                }
            }

            const scalar aveHtc = gSum(htc*magSf)/max(magSfTot, SMALL);

            // Calculate various averages of temperature
            const scalarMinMax TpMinMax = gMinMax(Tp);
            const scalar TpAvg = gAverage(Tp);
            const scalarMinMax TpNbrMinMax = gMinMax(TpNbr);
            const scalar TpNbrAvg = gAverage(TpNbr);

            Info<< nl
                << patch().boundaryMesh().mesh().name() << ':'
                << patch().name() << ':'
                << this->internalField().name() << " <- "
                << mpp.sampleRegion() << ':'
                << mpp.samplePatch() << ':'
                << this->internalField().name() << " :" << nl
                << " Heat transfer rate [W]:" << Q << nl
                << " Area [m^2]:" << magSfTot << nl
                << " Heat flux [W/m^2]:" << q << nl
                << " Area-averaged heat-transfer coefficient [W/m^2/K]:"
                << aveHtc << nl
                << " Wall temperature [K]"
                << " min:" << TpMinMax.min()
                << " max:" << TpMinMax.max()
                << " avg:" << TpAvg << nl
                << " Neighbour wall temperature [K]"
                << " min:" << TpNbrMinMax.min()
                << " max:" << TpNbrMinMax.max()
                << " avg:" << TpNbrAvg
                << nl << endl;
            
            // Handle data for file output
            if (canResetFile())
            {
                resetFile(patch().name());
            }

            if (canWriteHeader())
            {
                writeFileHeader(file());
            }

            if (canWriteToFile() && writeFile())
            {
                file()
                    << db().time().timeOutputValue() << token::TAB
                    << Q << token::TAB
                    << q << token::TAB
                    << aveHtc << token::TAB
                    << TpMinMax.min() << token::TAB
                    << TpMinMax.max() << token::TAB
                    << TpAvg << token::TAB
                    << TpNbrMinMax.min() << token::TAB
                    << TpNbrMinMax.max() << token::TAB
                    << TpNbrAvg << token::TAB
                    << endl;
            }

            // Store htc fields as patch fields of a volScalarField
            storeHTCFields(prefix_, qField, htc);
        }
    }
    else if (region_ == mtPorousFluid)
    {
        //I'm is porous fluid side
        const word psTName = IOobject::groupName(this->internalField().name(), "solid");

        const polyMesh& psMesh = 
            mesh.parent().lookupObject<polyMesh>(samplePorousRegion_);

        const volScalarField& psT = 
            psMesh.lookupObject<volScalarField>(psTName);
            
        const label psPatchi = psMesh.boundaryMesh().findPatchID(patch().name(), false);
        
        const fvPatch& psPatch =
            refCast<const fvMesh>(psMesh).boundary()[psPatchi];

        const fvPatchScalarField& psTp =  psT.boundaryField()[psPatchi];

        scalarField psTc = psTp.patchInternalField();

        const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField&
            psPatchField = refCast
            <const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField>
            (
                psTp
            );

        scalarField psKDelta = (psPatchField.kappa(psTp))*psPatch.deltaCoeffs();

        const mappedPatchBase& psMpp =
            mappedPatchFieldBase<scalar>::mapper
            (
                psPatch,
                psT.internalField()
            );

        //-Map from porous solid side to porous fluid side
        psMpp.reverseDistribute(psTc);
        psMpp.reverseDistribute(psKDelta);

        // TcNbr: solid temperature
        // Tc: porous fluid temperature
        // psTc: porous solid temperture
        const scalarField c(TcNbr*KDeltaNbr + psTc*psKDelta);

        const scalarField a(psKDelta + KDeltaNbr);
        const scalarField denominator (1.0/(a + KDelta));
        valueFraction() = a*denominator;
        refValue() = c/a;
        refGrad() = (qr + qrNbr)/kappa(Tp);

        source() = Zero;
        if (this->useImplicit())
        {
            scalarField TcNbr(nbrPatchField.patchInternalField());
            scalarField alphaDeltaNbr
            (
                nbrPatchField.alpha(TcNbr)*nbrPatch.deltaCoeffs()
            );

            mpp.distribute(alphaDeltaNbr);

            scalarField alphaDelta
            (
                alpha(*this)*patch().deltaCoeffs()
            );

            scalarField psTc = psTp.patchInternalField();
            scalarField psAlphaDelta
            (
                psPatchField.alpha(psTc)*psPatch.deltaCoeffs()
            );
            psMpp.reverseDistribute(psAlphaDelta);
            mpp.distribute(psAlphaDelta);

            scalarField beta(alphaDelta + alphaDeltaNbr + psAlphaDelta);

            // valueFraction() = (alphaDeltaNbr + psAlphaDelta)/beta;

            const basicThermo* nbrThermo =
                nbrMesh.cfindObject<basicThermo>(basicThermo::dictName);

            const basicThermo* localThermo =
                mesh.cfindObject<basicThermo>(basicThermo::dictName);
            const word psThermoName = 
                IOobject::groupName(basicThermo::dictName, "solid");

            const basicThermo* psThermo =
                psMesh.cfindObject<basicThermo>(psThermoName);
            
            const label patchi = patch().index();

            const scalarField& pp = localThermo->p().boundaryField()[patchi];
            const scalarField& ppNbr = nbrThermo->p().boundaryField()[samplePatchi];
            const scalarField& pspp = psThermo->p().boundaryField()[psPatchi];
            
            // mpp.distribute(ppNbr);
            //-the pressure in porous solid and soild is not used, so we needn't map

            const scalarField h1(localThermo->he(pp, Tp, patchi));
            const scalarField h2(nbrThermo->he(ppNbr, Tp, samplePatchi));
            const scalarField h3(psThermo->he(pspp, Tp, psPatchi));
            const scalarField rBeta(1.0/beta);
            const scalarField deltaH1(KDeltaNbr*denominator*(h2 - h1));
            const scalarField deltaH2(psKDelta*denominator*(h3 - h1));

            source() =
                alphaSfDelta()*
                (
                    deltaH1 + deltaH2
                    + (qr + qrNbr)*rBeta
                );
        }

        if (verbose_)
        {  
            // Calculate heat-transfer coeff based on the first definition
            const scalarField qField
            (
                kappaTp*snGrad()
            );

            // Calculate heat-transfer rate and heat flux
            const scalarField& magSf = patch().magSf();
            const scalar magSfTot = gSum(magSf);
            const scalar q = gSum(qField);
            const scalar Q = gSum(qField*magSf);

            const scalarField deltaT(TcNbr - Tp);
            scalarField htc(deltaT.size(), Zero);

            forAll(deltaT, i)
            {
                if (mag(deltaT[i]) > SMALL)
                {
                    htc[i] = qField[i]/deltaT[i];
                }
            }

            const scalar aveHtc = gSum(htc*magSf)/max(magSfTot, SMALL);

            // Calculate various averages of temperature
            const scalarMinMax TpMinMax = gMinMax(Tp);
            const scalar TpAvg = gAverage(Tp);
            const scalarMinMax TpNbrMinMax = gMinMax(TpNbr);
            const scalar TpNbrAvg = gAverage(TpNbr);

            Info<< nl
                << patch().boundaryMesh().mesh().name() << ':'
                << patch().name() << ':'
                << this->internalField().name() << " <- "
                << mpp.sampleRegion() << ':'
                << mpp.samplePatch() << ':'
                << this->internalField().name() << " :" << nl
                << " Heat transfer rate [W]:" << Q << nl
                << " Area [m^2]:" << magSfTot << nl
                << " Heat flux [W/m^2]:" << q << nl
                << " Area-averaged heat-transfer coefficient [W/m^2/K]:"
                << aveHtc << nl
                << " Wall temperature [K]"
                << " min:" << TpMinMax.min()
                << " max:" << TpMinMax.max()
                << " avg:" << TpAvg << nl
                << " Neighbour wall temperature [K]"
                << " min:" << TpNbrMinMax.min()
                << " max:" << TpNbrMinMax.max()
                << " avg:" << TpNbrAvg
                << nl << endl;
            
            // Handle data for file output
            if (canResetFile())
            {
                resetFile(patch().name() + "_porousFluid");
            }

            if (canWriteHeader())
            {
                writeFileHeader(file());
            }

            if (canWriteToFile() && writeFile())
            {
                file()
                    << db().time().timeOutputValue() << token::TAB
                    << Q << token::TAB
                    << q << token::TAB
                    << aveHtc << token::TAB
                    << TpMinMax.min() << token::TAB
                    << TpMinMax.max() << token::TAB
                    << TpAvg << token::TAB
                    << TpNbrMinMax.min() << token::TAB
                    << TpNbrMinMax.max() << token::TAB
                    << TpNbrAvg << token::TAB
                    << endl;
            }

            // Store htc fields as patch fields of a volScalarField
            storeHTCFields(prefix_, qField, htc);
        }
    }
    else if (region_ == mtPorousSolid)
    {
        //I'm in porous solid side
        const mappedPatchBase& pfMpp =
            mappedPatchFieldBase<scalar>::mapper
            (
                nbrPatch,
                nbrPatchField.internalField()
            );

        const polyMesh& sMesh = pfMpp.sampleMesh();
        const label sSamplePatchi = pfMpp.samplePolyPatch().index();
        const fvPatch& sNbrPatch =
            refCast<const fvMesh>(sMesh).boundary()[sSamplePatchi];

        const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField&
            sNbrPatchField = refCast
            <const turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField>
            (
                sNbrPatch.lookupPatchField<volScalarField, scalar>(TnbrName_)
            );
        
        scalarField sTcNbr(sNbrPatchField.patchInternalField());
        scalarField sTpNbr(sNbrPatchField);
        scalarField sKDeltaNbr = sNbrPatchField.kappa(TpNbr)*sNbrPatch.deltaCoeffs();
        
        // Map from solid side to porous fluid side
        pfMpp.distribute(sTcNbr);
        pfMpp.distribute(sKDeltaNbr);
        
        // Map from porous fluid side to my side
        // mpp.distribute(sTcNbr);
        // mpp.distribute(sKDeltaNbr);
        distribute(this->internalField().name() + "_sValue", sTcNbr);
        distribute(this->internalField().name() + "_sWeights", sKDeltaNbr);
        
        
        // TcNbr: porous fluid temperature
        // Tc: porous solid temperature
        // sTc: solid temperture
        const scalarField c(TcNbr*KDeltaNbr + sTcNbr*sKDeltaNbr);

        const scalarField a(sKDeltaNbr + KDeltaNbr);

        const scalarField denominator(1.0/(a + KDelta));
        valueFraction() = a*denominator;
        refValue() = c/a;
        refGrad() = (qr + qrNbr)/kappa(Tp);

        source() = Zero;
        if (this->useImplicit())
        {
            scalarField TcNbr(nbrPatchField.patchInternalField());
            scalarField alphaDeltaNbr
            (
                nbrPatchField.alpha(TcNbr)*nbrPatch.deltaCoeffs()
            );

            mpp.distribute(alphaDeltaNbr);

            scalarField alphaDelta
            (
                alpha(*this)*patch().deltaCoeffs()
            );

            scalarField sTcNbr(sNbrPatchField.patchInternalField());
            scalarField sAlphaDeltaNbr
            (
                sNbrPatchField.alpha(sTcNbr)*sNbrPatch.deltaCoeffs()
            );
            pfMpp.distribute(sAlphaDeltaNbr);
            mpp.distribute(sAlphaDeltaNbr);

            scalarField beta(alphaDelta + alphaDeltaNbr + sAlphaDeltaNbr);

            // valueFraction() = (alphaDeltaNbr + sAlphaDeltaNbr)/beta;

            const basicThermo* nbrThermo =
                nbrMesh.cfindObject<basicThermo>(basicThermo::dictName);

            const basicThermo* localThermo =
                mesh.cfindObject<basicThermo>(IOobject::groupName(basicThermo::dictName, "solid"));

            const basicThermo* sNbrThermo =
                sMesh.cfindObject<basicThermo>(basicThermo::dictName);

            const label patchi = patch().index();
            const scalarField& pp = localThermo->p().boundaryField()[patchi];
            scalarField ppNbr = nbrThermo->p().boundaryField()[samplePatchi];
            const scalarField& sppNbr = sNbrThermo->p().boundaryField()[sSamplePatchi];
            
            mpp.distribute(ppNbr);
            //-the pressure in soild is not used, so we needn't map

            const scalarField h1(localThermo->he(pp, Tp, patchi));
            const scalarField h2(nbrThermo->he(ppNbr, Tp, samplePatchi));
            const scalarField h3(sNbrThermo->he(sppNbr, Tp, sSamplePatchi));
            const scalarField rBeta(1.0/beta);
            const scalarField deltaH1(KDeltaNbr*denominator*(h2 - h1));
            const scalarField deltaH2(sKDeltaNbr*denominator*(h3 - h1));

            source() =
                alphaSfDelta()*
                (
                    deltaH1 + deltaH2
                    + (qr + qrNbr)*rBeta
                );
        }

        if (verbose_)
        {
            // Calculate heat-transfer coeff based on the first definition
            const scalarField qField
            (
                kappaTp*snGrad()
            );

            // Calculate heat-transfer rate and heat flux
            const scalarField& magSf = patch().magSf();
            const scalar magSfTot = gSum(magSf);
            const scalar q = gSum(qField);
            const scalar Q = gSum(qField*magSf);

            const scalarField deltaT(TcNbr - Tp);
            scalarField htc(deltaT.size(), Zero);

            forAll(deltaT, i)
            {
                if (mag(deltaT[i]) > SMALL)
                {
                    htc[i] = qField[i]/deltaT[i];
                }
            }

            const scalar aveHtc = gSum(htc*magSf)/max(magSfTot, SMALL);

            // Calculate various averages of temperature
            const scalarMinMax TpMinMax = gMinMax(Tp);
            const scalar TpAvg = gAverage(Tp);
            const scalarMinMax TpNbrMinMax = gMinMax(TpNbr);
            const scalar TpNbrAvg = gAverage(TpNbr);

            Info<< nl
                << patch().boundaryMesh().mesh().name() << ':'
                << patch().name() << ':'
                << this->internalField().name() << " <- "
                << mpp.sampleRegion() << ':'
                << mpp.samplePatch() << ':'
                << this->internalField().name() << " :" << nl
                << " Heat transfer rate [W]:" << Q << nl
                << " Area [m^2]:" << magSfTot << nl
                << " Heat flux [W/m^2]:" << q << nl
                << " Area-averaged heat-transfer coefficient [W/m^2/K]:"
                << aveHtc << nl
                << " Wall temperature [K]"
                << " min:" << TpMinMax.min()
                << " max:" << TpMinMax.max()
                << " avg:" << TpAvg << nl
                << " Neighbour wall temperature [K]"
                << " min:" << TpNbrMinMax.min()
                << " max:" << TpNbrMinMax.max()
                << " avg:" << TpNbrAvg
                << nl << endl;
            
            // Handle data for file output
            if (canResetFile())
            {
                resetFile(patch().name() + "_porousSolid");
            }

            if (canWriteHeader())
            {
                writeFileHeader(file());
            }

            if (canWriteToFile() && writeFile())
            {
                file()
                    << db().time().timeOutputValue() << token::TAB
                    << Q << token::TAB
                    << q << token::TAB
                    << aveHtc << token::TAB
                    << TpMinMax.min() << token::TAB
                    << TpMinMax.max() << token::TAB
                    << TpAvg << token::TAB
                    << TpNbrMinMax.min() << token::TAB
                    << TpNbrMinMax.max() << token::TAB
                    << TpNbrAvg << token::TAB
                    << endl;
            }

            // Store htc fields as patch fields of a volScalarField
            storeHTCFields(prefix_, qField, htc);
        }
    }
    else
    {
        FatalErrorInFunction
            << "Unknown region type: "<< regionTypeNames_[region_] << nl
            << "Valid types are: "
            <<flatOutput(regionTypeNames_.sortedToc()) << nl << exit(FatalError);
    }


    mixedFvPatchScalarField::updateCoeffs();

    // Restore tag
    UPstream::msgType(oldTag);
}

void turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::manipulateMatrix
(
    fvMatrix<scalar>& matrix,
    const label iMatrix,
    const direction cmpt
)
{
    FatalErrorInFunction
        << "This T BC does not support energy coupling "
        << exit(FatalError);
    // const polyMesh& mesh = patch().boundaryMesh().mesh();
    
    // label localPatchId = this->patch().index();
    
    // const label localNbrPatchId =  this->patch().patch().neighbPolyPatchID();

    // const label globalPatchID =
    //     matrix.lduMeshAssembly().patchLocalToGlobalMap()[iMatrix][localPatchId];

    // const label nbrMeshId = matrix.lduMeshAssembly().findNbrMeshId
    // (
    //     this->patch().patch(),
    //     iMatrix
    // );
    
    // const Field<scalar> intCoeffsCmpt
    // (
    //     matrix.internalCoeffs()[globalPatchID].component(cmpt)
    // );
    
    // scalarField phib(this->patch().size(),0.0);

    // if(phiName_ != "none")
    // {
    //     const surfaceScalarField* phi = mesh.cfindObject<surfaceScalarField>(phiName_);
    //     if(phi)
    //     {
    //         phib = phi->boundaryField()[patch().index()];
    //     }
    // }

    // scalarField source = (scalar(1.0) - this->valueFraction())*this->refGrad()*patch().magSf();

    // if(matrix.dimensions() == dimEnergy/dimTime)
    // {
    //     source *= kappa(*this) - phib/patch().deltaCoeffs();
    // }
    // else if(matrix.dimensions() == dimMass*dimTemperature/dimTime)
    // {
    //     source *= alpha(*this) - phib/patch().deltaCoeffs();
    // }
    // else
    // {
    //     FatalErrorInFunction
    //     << "Not supported Energy Equations"
    //     <<" available are: \"ddt(rho, T) + div(rhoPhi, T)\" "
    //     <<" or \"ddt(rhoCp, T) + div(rhoCpPhi, T)\" "
    //     <<abort(FatalError);
    // }

    // const labelList& faceMap =
    //     matrix.lduMeshAssembly().faceBoundMap()[iMatrix][localPatchId];

    // const labelList& myCells =
    //     matrix.lduMeshAssembly().cellBoundMap()[nbrMeshId][localNbrPatchId];

    // const labelList& nbrCells =
    //     matrix.lduMeshAssembly().cellBoundMap()[iMatrix][localPatchId];

    // forAll(faceMap, j)
    // {
    //     label globalFaceI = faceMap[j];

    //     label myCellI = myCells[j];
    //     label nbrCellI = nbrCells[j];

    //     const scalar intCorr = intCoeffsCmpt[j];
    //     const scalar srcCorr = source[j];

    //     // myCellI is the neighbour cell

    //     if (myCellI > nbrCellI)
    //     {
    //         if (matrix.asymmetric())
    //         {
    //             matrix.lower()[globalFaceI] -= intCorr;
    //         }
    //     }
    //     else
    //     {
    //         matrix.upper()[globalFaceI] -= intCorr;
    //     }

    //     matrix.diag()[myCellI] += intCorr;

    //     matrix.source()[myCellI] += srcCorr;
    // }
}

tmp<scalarField>
turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::alphaSfDelta() const
{
    return (alpha(*this)*patch().deltaCoeffs()*patch().magSf());
}

void turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField::write
(
    Ostream& os
) const
{
    mixedFvPatchScalarField::write(os);

    os.writeEntryIfDifferent<word>("Tnbr", "T", TnbrName_);
    os.writeEntryIfDifferent<word>("qrNbr", "none", qrNbrName_);
    os.writeEntryIfDifferent<word>("qr", "none", qrName_);
    os.writeEntry<scalar>("logInterval", logInterval_);


    os.writeEntryIfDifferent<bool>("verbose", false, verbose_);
    os.writeEntryIfDifferent<word>("prefix", "multiWorld", prefix_);

    // Write writeFile entries
    os.writeEntry<label>("writePrecision", writePrecision_);
    os.writeEntry<bool>("updateHeader", updateHeader_);
    os.writeEntry<bool>("writeToFile", writeToFile_);
    os.writeEntry<bool>("useUserTime", useUserTime_);
    
    os.writeEntry("regionType", regionTypeNames_[region_]);
    
    if(region_ != mtPorousSolid)
    {
        os.writeEntry("samplePorousRegion", samplePorousRegion_);
    }

    temperatureCoupledBase::write(os);
    mappedPatchFieldBase<scalar>::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    turbulentTemperaturePorousRadCoupledMixedFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace compressible
} // End namespace Foam


// ************************************************************************* //
