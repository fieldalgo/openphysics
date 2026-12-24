# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module: the C text and the build notes of an FMI 2.0 Co-Simulation unit. ``@NAME@`` marks are filled by ``state_space_export``.

The numbers are computed by the same text as in ``_fmu_source``. No header or schema of FMI is shipped. The signatures of the functions were
generated from ``fmi2FunctionTypes.h`` of FMI 2.0.5 (BSD-2-Clause); its notice is in the C text, in NOTICE and in docs/third-party.md.
"""
from . import _fmu_source

_COMMENT = (_fmu_source.COMMENT.replace("FMI 3.0 Co-Simulation", "FMI 2.0 Co-Simulation").replace("fmi3FunctionTypes.h of FMI 3.0.2", "fmi2FunctionTypes.h of FMI 2.0.5")
            .replace("(C) 2011 MODELISAR", "(C) 2008-2011 MODELISAR"))

#: Texts for the logger are formats of printf in which "#" is special too: they hold neither "%" nor "#".
SOURCE = _COMMENT + r"""/* FMI2_OVERRIDE_FUNCTION_PREFIX is defined for a shared library, whose functions have no prefix. */
#ifndef FMI2_OVERRIDE_FUNCTION_PREFIX
#define FMI2_FUNCTION_PREFIX @ID@_
#endif
#include "fmi2Functions.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define TOKEN "@TOKEN@"
#define INPUTS @INPUTS@
#define OUTPUTS @OUTPUTS@
#define MODES @MODES@

@DATA@
typedef struct {
    double time, stop, u[INPUTS], x[STATES];
    int failed;
    fmi2ComponentEnvironment environment;
    fmi2CallbackLogger log;
    char *name;
} Model;

""" + _fmu_source.RESTART + r"""
static fmi2Status fail(Model *m, const char *text) {
    if (m && m->log) m->log(m->environment, m->name, fmi2Error, "logStatusError", text);
    return fmi2Error;
}

@STEP@
""" + _fmu_source.OUTPUT + r"""
const char *fmi2GetTypesPlatform(void) { return fmi2TypesPlatform; }
const char *fmi2GetVersion(void) { return fmi2Version; }

/* The strings and the structure of callbacks belong to the caller and are valid during this call only. */
fmi2Component fmi2Instantiate(fmi2String instanceName, fmi2Type fmuType, fmi2String fmuGUID, fmi2String fmuResourceLocation,
        const fmi2CallbackFunctions *functions, fmi2Boolean visible, fmi2Boolean loggingOn) {
    Model *m;
    (void)fmuResourceLocation; (void)visible; (void)loggingOn;
    if (!functions || !instanceName) return NULL;
    if (fmuType != fmi2CoSimulation || !fmuGUID || strcmp(fmuGUID, TOKEN)) {
        if (functions->logger) functions->logger(functions->componentEnvironment, instanceName, fmi2Error, "logStatusError",
                                                 "wrong fmuGUID, or Model Exchange was asked for");
        return NULL;
    }
    m = (Model *)calloc(1, sizeof *m + strlen(instanceName) + 1);
    if (!m) return NULL;
    m->environment = functions->componentEnvironment;
    m->log = functions->logger;
    m->name = strcpy((char *)(m + 1), instanceName);
    restart(m);
    return m;
}

void fmi2FreeInstance(fmi2Component c) { free(c); }

fmi2Status fmi2SetDebugLogging(fmi2Component c, fmi2Boolean loggingOn, size_t nCategories, const fmi2String categories[]) {
    (void)c; (void)loggingOn; (void)nCategories; (void)categories;
    return fmi2OK;
}

fmi2Status fmi2SetupExperiment(fmi2Component c, fmi2Boolean toleranceDefined, fmi2Real tolerance, fmi2Real startTime,
        fmi2Boolean stopTimeDefined, fmi2Real stopTime) {
    Model *m = (Model *)c;
    (void)toleranceDefined; (void)tolerance;
    m->time = startTime;
    m->stop = stopTimeDefined ? stopTime : HUGE_VAL;
    return fmi2OK;
}

fmi2Status fmi2EnterInitializationMode(fmi2Component c) { (void)c; return fmi2OK; }
fmi2Status fmi2ExitInitializationMode(fmi2Component c) { (void)c; return fmi2OK; }
fmi2Status fmi2Terminate(fmi2Component c) { (void)c; return fmi2OK; }
fmi2Status fmi2Reset(fmi2Component c) { restart((Model *)c); return fmi2OK; }

/* Value references: 0 is the time, then the inputs, then the outputs. */
fmi2Status fmi2GetReal(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, fmi2Real value[]) {
    Model *m = (Model *)c;
    size_t i;
    for (i = 0; i < nvr; i++) {
        size_t r = vr[i];
        if (r > INPUTS + OUTPUTS) return fail(m, "fmi2GetReal: unknown value reference");
        value[i] = r == 0 ? m->time : r <= INPUTS ? m->u[r - 1] : output(m, r - 1 - INPUTS);
    }
    return fmi2OK;
}

fmi2Status fmi2SetReal(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, const fmi2Real value[]) {
    Model *m = (Model *)c;
    size_t i;
    for (i = 0; i < nvr; i++) {
        size_t r = vr[i];
        if (r < 1 || r > INPUTS) return fail(m, "fmi2SetReal: only inputs can be set");
        if (!(fabs(value[i]) <= 1e300)) return fail(m, "fmi2SetReal: an input is not a finite number; none was set");
    }
    for (i = 0; i < nvr; i++) m->u[vr[i] - 1] = value[i];
    return fmi2OK;
}

fmi2Status fmi2DoStep(fmi2Component c, fmi2Real currentCommunicationPoint, fmi2Real communicationStepSize,
        fmi2Boolean noSetFMUStatePriorToCurrentPoint) {
    Model *m = (Model *)c;
    size_t n;
    (void)noSetFMUStatePriorToCurrentPoint;
    if (m->failed) return fail(m, "fmi2DoStep: the state is not finite since an earlier step; reset the unit");
    if (!(communicationStepSize > 0 && communicationStepSize <= 1e300)) return fail(m, "fmi2DoStep: the step size must be positive and finite");
    if (!(fabs(currentCommunicationPoint - m->time) <= 1e-6 * communicationStepSize + 1e-15 * fabs(m->time)))
        return fail(m, "fmi2DoStep: the step must start at the time that the unit has reached; reset the unit to start again");
    if (past(m, currentCommunicationPoint + communicationStepSize, communicationStepSize))
        return fail(m, "fmi2DoStep: the step ends after the stop time");
    advance(m, communicationStepSize);
    for (n = 0; n < STATES; n++) {
        if (!(fabs(m->x[n]) <= 1e300)) {
            m->failed = 1;
            return fail(m, "fmi2DoStep: the state is not finite; check the inputs");
        }
    }
    m->time = currentCommunicationPoint + communicationStepSize;
    return fmi2OK;
}

/* Steps are never pending or cut short: a status that this model cannot give is answered with fmi2Discard. */
fmi2Status fmi2GetStatus(fmi2Component c, const fmi2StatusKind s, fmi2Status *value) {
    (void)c; (void)s; (void)value;
    return fmi2Discard;
}
fmi2Status fmi2GetRealStatus(fmi2Component c, const fmi2StatusKind s, fmi2Real *value) {
    if (s != fmi2LastSuccessfulTime) return fmi2Discard;
    *value = ((Model *)c)->time;
    return fmi2OK;
}
fmi2Status fmi2GetIntegerStatus(fmi2Component c, const fmi2StatusKind s, fmi2Integer *value) {
    (void)c; (void)s; (void)value;
    return fmi2Discard;
}
fmi2Status fmi2GetBooleanStatus(fmi2Component c, const fmi2StatusKind s, fmi2Boolean *value) {
    (void)c;
    if (s != fmi2Terminated) return fmi2Discard;
    *value = fmi2False;
    return fmi2OK;
}
fmi2Status fmi2GetStringStatus(fmi2Component c, const fmi2StatusKind s, fmi2String *value) {
    (void)c; (void)s; (void)value;
    return fmi2Discard;
}

/* There are no variables of these types; asking for none of them is no error. */
#define NONE(name, type) fmi2Status name(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, type value[]) { \
    (void)vr; (void)value; return nvr ? fail((Model *)c, #name ": this model has no variable of this type") : fmi2OK; }
NONE(fmi2GetInteger, fmi2Integer)
NONE(fmi2GetBoolean, fmi2Boolean)
NONE(fmi2GetString, fmi2String)
NONE(fmi2SetInteger, const fmi2Integer)
NONE(fmi2SetBoolean, const fmi2Boolean)
NONE(fmi2SetString, const fmi2String)

/* The rest of FMI, which this model does not support. */
#define UNSUPPORTED(name) return fail((Model *)c, #name " is not supported by this model")
fmi2Status fmi2GetFMUstate(fmi2Component c, fmi2FMUstate *FMUstate) { (void)FMUstate; UNSUPPORTED(fmi2GetFMUstate); }
fmi2Status fmi2SetFMUstate(fmi2Component c, fmi2FMUstate FMUstate) { (void)FMUstate; UNSUPPORTED(fmi2SetFMUstate); }
fmi2Status fmi2FreeFMUstate(fmi2Component c, fmi2FMUstate *FMUstate) { (void)FMUstate; UNSUPPORTED(fmi2FreeFMUstate); }
fmi2Status fmi2SerializedFMUstateSize(fmi2Component c, fmi2FMUstate FMUstate, size_t *size) {
    (void)FMUstate; (void)size; UNSUPPORTED(fmi2SerializedFMUstateSize);
}
fmi2Status fmi2SerializeFMUstate(fmi2Component c, fmi2FMUstate FMUstate, fmi2Byte serializedState[], size_t size) {
    (void)FMUstate; (void)serializedState; (void)size; UNSUPPORTED(fmi2SerializeFMUstate);
}
fmi2Status fmi2DeSerializeFMUstate(fmi2Component c, const fmi2Byte serializedState[], size_t size, fmi2FMUstate *FMUstate) {
    (void)serializedState; (void)size; (void)FMUstate; UNSUPPORTED(fmi2DeSerializeFMUstate);
}
fmi2Status fmi2GetDirectionalDerivative(fmi2Component c, const fmi2ValueReference vUnknown_ref[], size_t nUnknown,
        const fmi2ValueReference vKnown_ref[], size_t nKnown, const fmi2Real dvKnown[], fmi2Real dvUnknown[]) {
    (void)vUnknown_ref; (void)nUnknown; (void)vKnown_ref; (void)nKnown; (void)dvKnown; (void)dvUnknown;
    UNSUPPORTED(fmi2GetDirectionalDerivative);
}
fmi2Status fmi2SetRealInputDerivatives(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, const fmi2Integer order[],
        const fmi2Real value[]) {
    (void)vr; (void)nvr; (void)order; (void)value; UNSUPPORTED(fmi2SetRealInputDerivatives);
}
fmi2Status fmi2GetRealOutputDerivatives(fmi2Component c, const fmi2ValueReference vr[], size_t nvr, const fmi2Integer order[],
        fmi2Real value[]) {
    (void)vr; (void)nvr; (void)order; (void)value; UNSUPPORTED(fmi2GetRealOutputDerivatives);
}
fmi2Status fmi2CancelStep(fmi2Component c) { UNSUPPORTED(fmi2CancelStep); }
fmi2Status fmi2EnterEventMode(fmi2Component c) { UNSUPPORTED(fmi2EnterEventMode); }
fmi2Status fmi2NewDiscreteStates(fmi2Component c, fmi2EventInfo *fmi2eventInfo) { (void)fmi2eventInfo; UNSUPPORTED(fmi2NewDiscreteStates); }
fmi2Status fmi2EnterContinuousTimeMode(fmi2Component c) { UNSUPPORTED(fmi2EnterContinuousTimeMode); }
fmi2Status fmi2CompletedIntegratorStep(fmi2Component c, fmi2Boolean noSetFMUStatePriorToCurrentPoint, fmi2Boolean *enterEventMode,
        fmi2Boolean *terminateSimulation) {
    (void)noSetFMUStatePriorToCurrentPoint; (void)enterEventMode; (void)terminateSimulation; UNSUPPORTED(fmi2CompletedIntegratorStep);
}
fmi2Status fmi2SetTime(fmi2Component c, fmi2Real time) { (void)time; UNSUPPORTED(fmi2SetTime); }
fmi2Status fmi2SetContinuousStates(fmi2Component c, const fmi2Real x[], size_t nx) { (void)x; (void)nx; UNSUPPORTED(fmi2SetContinuousStates); }
fmi2Status fmi2GetDerivatives(fmi2Component c, fmi2Real derivatives[], size_t nx) { (void)derivatives; (void)nx; UNSUPPORTED(fmi2GetDerivatives); }
fmi2Status fmi2GetEventIndicators(fmi2Component c, fmi2Real eventIndicators[], size_t ni) {
    (void)eventIndicators; (void)ni; UNSUPPORTED(fmi2GetEventIndicators);
}
fmi2Status fmi2GetContinuousStates(fmi2Component c, fmi2Real x[], size_t nx) { (void)x; (void)nx; UNSUPPORTED(fmi2GetContinuousStates); }
fmi2Status fmi2GetNominalsOfContinuousStates(fmi2Component c, fmi2Real x_nominal[], size_t nx) {
    (void)x_nominal; (void)nx; UNSUPPORTED(fmi2GetNominalsOfContinuousStates);
}
"""

#: documentation/index.html: the standard asks for a way to build a unit with sources
NOTES = """<!DOCTYPE html>
<html lang="en">
<head><meta charset="utf-8"><title>@NAME@</title></head>
<body>
<h1>@NAME@</h1>
<p>@DESCRIPTION@.</p>
<p>An FMI 2.0 Co-Simulation unit with C sources and no binaries, written by galerkin. Inputs are constant over a communication step, and the step is
then exact for any size.</p>
<h2>Build a shared library</h2>
<p>Most tools do this themselves. By hand, with the FMI 2.0 headers in the folder <code>headers</code> and the unpacked unit as the current folder:</p>
<pre>mkdir -p binaries/linux64
cc -std=c99 -O2 -shared -fPIC -DFMI2_OVERRIDE_FUNCTION_PREFIX -Iheaders -o binaries/linux64/@ID@.so sources/@ID@.c -lm</pre>
<p>Without <code>FMI2_OVERRIDE_FUNCTION_PREFIX</code> every function has the prefix <code>@ID@_</code>, for linking units statically. The headers of FMI are not
in the unit; they are at <a href="https://fmi-standard.org">fmi-standard.org</a>.</p>
<h2>Licence</h2>
<p>The code in <code>sources</code> is Copyright 2026 Yongha Kim (FieldAlgo), Apache-2.0. The signatures of the FMI functions come from
<code>fmi2FunctionTypes.h</code> of FMI 2.0.5, 2-Clause BSD; its notice is at the top of the C file.</p>
</body>
</html>
"""
