    const wordList porousNames(rp["porous"]);

    PtrList<fvMesh> porousRegions(porousNames.size());

    forAll(porousNames, i)
    {
        if (args.dryRun() || args.found("dry-run-write"))
        {
            Info
                << "Operating in 'dry-run' mode:"
                << " case will run for 1 time step.  "
                << "All checks assumed OK on a clean exit" << endl;

            FieldBase::allowConstructFromLargerSize = true;

            // Create a simplified 1D mesh and attempt to re-create boundary
            // conditions
            porousRegions.set
            (
                i,
                new simplifiedMeshes::columnFvMesh(runTime, porousNames[i])
            );

            // Stop after 1 iteration of the simplified mesh

            if (args.found("dry-run-write"))
            {
                // Using saWriteNow triggers function objects execute(), write()
                runTime.stopAt(Time::saWriteNow);

                // Make sure mesh gets output to the current time (since
                // instance no longer constant)
                porousRegions[i].setInstance(runTime.timeName());
            }
            else
            {
                // Using saNoWriteNow triggers function objects execute(),
                // but not write()
                runTime.stopAt(Time::saNoWriteNow);
            }

            functionObject::outputPrefix = "postProcessing-dry-run";
        }
        else
        {
            Info<< "Create porous mesh for region:[ " << porousNames[i]<<" ]"
                << " for time = " << runTime.timeName() << nl << endl;

            porousRegions.set
            (
                i,
                new fvMesh
                (
                    IOobject
                    (
                        porousNames[i],
                        runTime.timeName(),
                        runTime,
                        IOobject::MUST_READ
                    )
                )
            );
        }
    }
