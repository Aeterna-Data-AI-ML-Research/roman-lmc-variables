"""Require support under an alternate calibration and across separate transit events."""

import numpy as np

from roman_lmc_17det_core import route_candidate
from roman_lmc_followup_scoring import DEPTH, templates
from roman_lmc_microstamps_secondary import centered
from roman_lmc_night_errors import error_arms, segment_levels
from roman_lmc_night_transits import prepare


def corrected_operator(flux,error,response,multiplier,segments):
    corrected = flux*multiplier
    native_loss = segment_levels(flux,segments)*response
    response = native_loss*multiplier/segment_levels(corrected,segments)
    return corrected,error*multiplier,response


def event_evidence(t, bank, signal, noise, indices):
    component, periods, _, epochs = bank
    weights = component[:,indices].T/noise
    cycle = np.floor((t[None,:]-epochs[indices,None])/periods[indices,None]+.5).astype(int)
    cycle -= cycle.min(axis=1,keepdims=True)
    n = len(indices)
    evidence = np.zeros((n,cycle.max()+1))
    information = np.zeros_like(evidence)
    samples = np.zeros_like(evidence)
    index = (np.arange(n)[:,None],cycle)
    np.add.at(evidence,index,-signal*weights)
    np.add.at(information,index,weights**2)
    np.add.at(samples,index,component[:,indices].T>=.5)
    supported = samples>=2
    credit = np.where(supported,np.maximum(evidence,0.),0.)
    snr = np.divide(evidence,np.sqrt(information),out=np.zeros_like(evidence),where=information>0)
    share = np.divide(credit.max(axis=1),credit.sum(axis=1),out=np.ones(n),where=credit.sum(axis=1)>0)
    return share, np.sum(supported & (snr>=.5),axis=1)


class PhaseEventVetter:
    """Evaluate a fixed alternate calibration at the primary ephemeris."""

    def __init__(self, t, segments, flux, err, response, settings):
        self.t, self.settings = t,settings
        component = templates(t)[0]
        if not component.shape[1]:
            self.alternate_score = np.empty(0)
            return
        native = component*response[:,None]
        weight, scale = error_arms(t,segments,np.array([flux,err]),(1.,0.),native)[2]
        signal, noise, self.basis = prepare(segments,flux,weight,component)
        self.alternate_score = -signal@self.basis
        self.native_delta = centered(native,segments,noise**-2).T/noise
        self.injected_scale = scale(DEPTH)

    def baseline(self, bank, signal, noise, indices):
        share, count = event_evidence(self.t,bank,signal[None,:],noise,indices)
        reasons = []
        if self.alternate_score[indices[0]]<self.settings['alternate_min_z']:
            reasons.append('alternate_calibration')
        if share[0]>self.settings['maximum_event_share'] or count[0]<self.settings['minimum_half_sigma_events']:
            reasons.append('event_consistency')
        return reasons

    def reject(self, bank, signal, noise, indices, injection_indices):
        share, count = event_evidence(self.t,bank,signal,noise,indices)
        alternative = self.alternate_score[indices] + DEPTH*np.einsum(
            'ij,ji->i',self.native_delta[injection_indices],self.basis[:,indices])
        alternative *= self.injected_scale[injection_indices]
        return ((alternative<self.settings['alternate_min_z']) |
                (share>self.settings['maximum_event_share']) |
                (count<self.settings['minimum_half_sigma_events']))


def route_with_vetting(result, harmonic, thresholds):
    original = route_candidate(result,harmonic,thresholds)
    if original['track']=='TRANSIT_ECLIPSE_CANDIDATE' and not result['vetted_alert']:
        return dict(track='QUIET_OR_REJECTED',route='phase_or_event_veto')
    return original
