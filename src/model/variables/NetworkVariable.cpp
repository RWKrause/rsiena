/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: NetworkVariable.cpp
 *
 * Description: This file contains the implementation of the
 * NetworkVariable class.
 *****************************************************************************/
#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <R_ext/Print.h>
#include <R_ext/Arith.h>
#include <Rinternals.h>
#include "NetworkVariable.h"
#include "network/NetworkUtils.h"
#include "utils/Utils.h"
#include "utils/Random.h"
#include "utils/FastMath.h"
#include "data/ActorSet.h"
#include "network/Network.h"
#include "network/TieIterator.h"
#include "network/OneModeNetwork.h"
#include "network/IncidentTieIterator.h"
#include "network/iterators/UnionTieIterator.h"
#include "data/NetworkLongitudinalData.h"
#include "data/ConstantDyadicCovariate.h"
#include "data/ChangingDyadicCovariate.h"
#include "data/OneModeNetworkLongitudinalData.h"
#include "model/EpochSimulation.h"
#include "model/SimulationActorSet.h"
#include "model/Model.h"
#include "model/EffectInfo.h"
#include "model/effects/NetworkEffect.h"
#include "model/tables/Cache.h"
#include "model/tables/NetworkCache.h"
#include "model/ml/NetworkChange.h"
#include "model/filters/PermittedChangeFilter.h"
#include "model/ml/Chain.h"
#include "model/settings/Setting.h"

#include <algorithm>
#include <vector>
#include <cmath>

#include <R_ext/Error.h>
#include <R_ext/Print.h>
#include <R_ext/Arith.h>
#include <Rinternals.h>

using namespace std;

namespace
{
// Error text with the details that were printed with Rprintf before (which
// must not be called on a worker thread).
string nanScoreMessage(const char * what, int i, int ego, int alter, int m)
{
	return string(what) + " (effect " + to_string(i) + ", ego " +
		to_string(ego) + ", alter " + to_string(alter) + ", m " +
		to_string(m) + ")";
}

// a number for users: 1.2e+05, -3.4, nan, inf
string numberText(double x)
{
	char buffer[32];
	snprintf(buffer, sizeof(buffer), "%.3g", x);
	return buffer;
}

// the name of an effect as in the effects object: shortName, with its
// interaction variable(s) if any, of the dependent variable
string effectLabel(const siena::Effect * pEffect, const char * type)
{
	const siena::EffectInfo * pInfo = pEffect->pEffectInfo();
	string label = "'" + pInfo->effectName();
	if (!pInfo->interactionName1().empty())
	{
		label += " " + pInfo->interactionName1();
	}
	label += "'";
	if (string(type) != "eval")
	{
		label += " (" + string(type) + ")";
	}
	return label;
}

// scores[i] -= contributions[i][alters[q]] * probabilities[alters[q]] for
// q = 0, 1, ... in this order, for each effect i (accumulateScores). Four
// effects at a time, so that four independent sums are in flight.
void subtractExpectations(double * const * contributions, int effectCount,
	const int * alters, int alterCount, const double * probabilities,
	double * scores)
{
	int i = 0;
	for (; i + 4 <= effectCount; i += 4)
	{
		const double * c0 = contributions[i];
		const double * c1 = contributions[i + 1];
		const double * c2 = contributions[i + 2];
		const double * c3 = contributions[i + 3];
		double s0 = scores[i];
		double s1 = scores[i + 1];
		double s2 = scores[i + 2];
		double s3 = scores[i + 3];
		for (int q = 0; q < alterCount; q++)
		{
			int j = alters[q];
			double pj = probabilities[j];
			s0 -= c0[j] * pj;
			s1 -= c1[j] * pj;
			s2 -= c2[j] * pj;
			s3 -= c3[j] * pj;
		}
		scores[i] = s0;
		scores[i + 1] = s1;
		scores[i + 2] = s2;
		scores[i + 3] = s3;
	}
	for (; i < effectCount; i++)
	{
		const double * c = contributions[i];
		double s = scores[i];
		for (int q = 0; q < alterCount; q++)
		{
			int j = alters[q];
			s -= c[j] * probabilities[j];
		}
		scores[i] = s;
	}
}
}

namespace siena
{

SEXP getMiniStepDF(const MiniStep& miniStep);

// ----------------------------------------------------------------------------
// Section: Construction
// ----------------------------------------------------------------------------

/**
 * Creates a new network variable for the given observed data.
 * @param pSimulation the owner of this variable
 */
NetworkVariable::NetworkVariable(NetworkLongitudinalData * pData,
	EpochSimulation * pSimulation) :
		DependentVariable(pData->name(),
			pData->pActorSet(),
			pSimulation)
{
	this->lpData = pData;
	this->lpSenders = pSimulation->pSimulationActorSet(pData->pSenders());
	this->lpReceivers = pSimulation->pSimulationActorSet(pData->pReceivers());
	this->lpNetwork = 0;
	this->lactiveStructuralTieCount = new int[this->n()];
	int numberOfAlters;
	this->loneMode = pData->oneModeNetwork();
	if (this->loneMode)
	{
		this->lpNetwork = new OneModeNetwork(this->n(), false);
		numberOfAlters = this->m();
		this->lpermitted = new bool[this->m()];
		this->lprobabilities = new double[numberOfAlters];
	}
	else
	{
		this->lpNetwork = new Network(this->n(), this->m());
		numberOfAlters = this->m() + 1;
		// then numberOfAlters really is a misnomer
		this->lpermitted = new bool[numberOfAlters];
		this->lprobabilities = new double[numberOfAlters];
	}
	for (int i = 0; i < numberSettings(); i++) {
		lsettings[i]->initSetting(lpNetwork);
	}
	this->lsymmetricEvaluationEffectContribution = new double * [2];
	this->lsymmetricEndowmentEffectContribution = new double * [2];
	this->lsymmetricCreationEffectContribution = new double * [2];

	// Effect-major: [effect][alter], each effect one contiguous array of
	// numberOfAlters (was [alter][effect]; same values)
	this->levaluationEffectCount =
		pSimulation->pModel()->rEvaluationEffects(pData->name()).size();
	this->lendowmentEffectCount =
		pSimulation->pModel()->rEndowmentEffects(pData->name()).size();
	this->lcreationEffectCount =
		pSimulation->pModel()->rCreationEffects(pData->name()).size();
	this->levaluationEffectContribution =
		new double * [this->levaluationEffectCount + 1];
	this->lendowmentEffectContribution =
		new double * [this->lendowmentEffectCount + 1];
	this->lcreationEffectContribution =
		new double * [this->lcreationEffectCount + 1];
	for (int i = 0; i < this->levaluationEffectCount; i++)
	{
		this->levaluationEffectContribution[i] = new double[numberOfAlters];
	}
	for (int i = 0; i < this->lendowmentEffectCount; i++)
	{
		this->lendowmentEffectContribution[i] = new double[numberOfAlters];
	}
	for (int i = 0; i < this->lcreationEffectCount; i++)
	{
		this->lcreationEffectContribution[i] = new double[numberOfAlters];
	}
	for (int i = 0; i < 2; i++)
	{
		this->lsymmetricEvaluationEffectContribution[i] =
			new double[pSimulation->pModel()->
				rEvaluationEffects(pData->name()).size()];
		this->lsymmetricEndowmentEffectContribution[i] =
			new double[pSimulation->pModel()->
				rEndowmentEffects(pData->name()).size()];
		this->lsymmetricCreationEffectContribution[i] =
			new double[pSimulation->pModel()->
				rCreationEffects(pData->name()).size()];
	}

	this->lpNetworkCache =
		pSimulation->pCache()->pNetworkCache(this->lpNetwork);

	this->lalter = 0;

	this->lnetworkModelType = NetworkModelType(pData->modelType());
	// this is a conversion of type integer to enum type NetworkModelType
	this->lnetworkModelTypeDoubleStep = false;
	this->lnetworkDoubleStepProb = 0;

	if (this->loneMode)
	{
		if (this->lnetworkModelType == DOUBLESTEP25)
		{
			this->lnetworkModelTypeDoubleStep = true;
			this->lnetworkDoubleStepProb = 0.25;
		}
		if (this->lnetworkModelType == DOUBLESTEP50)
		{
			this->lnetworkModelTypeDoubleStep = true;
			this->lnetworkDoubleStepProb = 0.50;
		}
		if (this->lnetworkModelType == DOUBLESTEP75)
		{
			this->lnetworkModelTypeDoubleStep = true;
			this->lnetworkDoubleStepProb = 0.75;
		}
		if (this->lnetworkModelType == DOUBLESTEP100)
		{
			this->lnetworkModelTypeDoubleStep = true;
			this->lnetworkDoubleStepProb = 1.00;
		}
	}
}


/**
 * Deallocates this variable object.
 */
NetworkVariable::~NetworkVariable()
{
	for (int i = 0; i < numberSettings(); i++) {
		lsettings[i]->terminateSetting(lpNetwork);
	}
	delete this->lpNetwork;

	delete[] this->lactiveStructuralTieCount;
	delete[] this->lpermitted;
	delete[] this->lprobabilities;

	// Delete arrays of contributions (one per effect)
	for (int i = 0; i < this->levaluationEffectCount; i++)
	{
		delete[] this->levaluationEffectContribution[i];
	}
	for (int i = 0; i < this->lendowmentEffectCount; i++)
	{
		delete[] this->lendowmentEffectContribution[i];
	}
	for (int i = 0; i < this->lcreationEffectCount; i++)
	{
		delete[] this->lcreationEffectContribution[i];
	}

	for (int i = 0; i < 2; i++)
	{
		delete[] this->lsymmetricEvaluationEffectContribution[i];
		delete[] this->lsymmetricEndowmentEffectContribution[i];
		delete[] this->lsymmetricCreationEffectContribution[i];
	}

	delete[] this->levaluationEffectContribution;
	delete[] this->lendowmentEffectContribution;
	delete[] this->lcreationEffectContribution;

	delete[] this->lsymmetricEvaluationEffectContribution;
	delete[] this->lsymmetricEndowmentEffectContribution;
	delete[] this->lsymmetricCreationEffectContribution;

	this->lsymmetricEvaluationEffectContribution = 0;
	this->lsymmetricEndowmentEffectContribution = 0;
	this->lsymmetricCreationEffectContribution = 0;
	this->levaluationEffectContribution = 0;
	this->lendowmentEffectContribution = 0;
	this->lcreationEffectContribution = 0;
	this->lpData = 0;
	this->lpNetwork = 0;
	this->lactiveStructuralTieCount = 0;
	this->lpermitted = 0;
	this->lprobabilities = 0;

	// no need to delete lpChangeContribution since this is
	// handled by the MiniStep

	deallocateVector(this->lpermittedChangeFilters);
}


/**
 * Adds the given filter of permissible changes to the filters of this
 * variable. This variable becomes the owner of the filter, which means that
 * the filter will be deleted as soon as this variable is deleted.
 */
void NetworkVariable::addPermittedChangeFilter(PermittedChangeFilter * pFilter)
{
	this->lpermittedChangeFilters.push_back(pFilter);
}



// ----------------------------------------------------------------------------
// Section: Accessors
// ----------------------------------------------------------------------------

/**
 * Returns the set of actors acting as tie senders.
 */
const SimulationActorSet * NetworkVariable::pSenders() const
{
	return this->lpSenders;
}


/**
 * Returns the set of actors acting as tie receivers.
 */
const SimulationActorSet * NetworkVariable::pReceivers() const
{
	return this->lpReceivers;
}


/**
 * Returns the second dimension of this variable, namely, how many values
 * correspond to each actor. This number equals the number of receivers for
 * network variables.
 */
int NetworkVariable::m() const
{
	return this->lpReceivers->n();
}


/**
 * Indicates if this is a one-mode network, an attribute of the network
 */
bool NetworkVariable::oneModeNetwork() const
{
	return this->loneMode;
}


/**
 * Returns the longitudinal data object this variable is based on.
 */
LongitudinalData * NetworkVariable::pData() const
{
	return this->lpData;
}

/**
 * Sets the model type.
 */
void NetworkVariable::networkModelType(int type)
{
	this->lnetworkModelType = NetworkModelType(type);
}

/**
 * Returns the model type.
 */
NetworkModelType NetworkVariable::networkModelType() const
{
	return this->lnetworkModelType;
}

/**
 * Returns whether the model type is one of the symmetric type b models.
 */

bool NetworkVariable::networkModelTypeB() const
{
	return this->lnetworkModelType == BFORCE ||
		this->lnetworkModelType == BAGREE || this->lnetworkModelType == BJOINT;
}

/**
 * Returns whether the model type is one of the double step models.
 */

bool NetworkVariable::networkModelTypeDoubleStep() const
{
	return this->lnetworkModelTypeDoubleStep;
}

/**
 * Returns the probability for the DOUBLESTEP model.
 */
double NetworkVariable::networkDoubleStepProb() const
{
	return this->lnetworkDoubleStepProb;
}


// ----------------------------------------------------------------------------
// Section: Initialization
// ----------------------------------------------------------------------------

/**
 * Initializes this variable as of the beginning of the given period.
 */
void NetworkVariable::initialize(int period)
{
	DependentVariable::initialize(period);

	// Copy the respective observation

	if (this->oneModeNetwork())
	{
		OneModeNetwork * pNetwork =
			(OneModeNetwork *) this->lpNetwork;
		const OneModeNetwork * pObservedNetwork =
			(const OneModeNetwork *) this->lpData->pNetwork(period);

		// Use the copy assignment operator
		(*pNetwork) = (*pObservedNetwork);
	}
	else
	{
		// Use the copy assignment operator
		(*this->lpNetwork) = (*this->lpData->pNetwork(period));
	}

	// Initialize the counters with all structural ties, including those to
	// inactive actors.

	for (int i = 0; i < this->n(); i++)
	{
		this->lactiveStructuralTieCount[i] =
			this->lpData->structuralTieCount(i, period);
	}

	// Now subtract the structural ties to initially inactive actors.

	for (int i = 0; i < this->m(); i++)
	{
		if (!this->pReceivers()->active(i))
		{
			for (IncidentTieIterator iter =
					this->lpData->pStructuralTieNetwork(period)->inTies(i, "nwva");
				iter.valid();
				iter.next())
			{
				this->lactiveStructuralTieCount[iter.actor()]--;
			}
		}
	}

}


/**
 * Returns the current state of the network.
 */
Network * NetworkVariable::pNetwork() const
{
	return this->lpNetwork;
}


// ----------------------------------------------------------------------------
// Section: Composition change
// ----------------------------------------------------------------------------

/**
 * Updates the current network and other variables when an actor becomes
 * active.
 */
void NetworkVariable::actOnJoiner(const SimulationActorSet * pActorSet,
	int actor)
{
	DependentVariable::actOnJoiner(pActorSet, actor);

	const Network * pStartNetwork = this->lpData->pNetwork(this->period());

	if (pActorSet == this->pSenders())
	{
		// Activate the ties to active receivers according to the
		// initial observation of the period.

		for (IncidentTieIterator iter = pStartNetwork->outTies(actor);
			iter.valid();
			iter.next())
		{
			if (this->pReceivers()->active(iter.actor()))
			{
				this->lpNetwork->setTieValue(actor,
					iter.actor(),
					iter.value());
			}
		}

		// The rates need to be recalculated.
		this->invalidateRates();
	}

	if (pActorSet == this->pReceivers())
	{
		// Activate the ties from active senders according to the
		// initial observation of the period.

		for (IncidentTieIterator iter = pStartNetwork->inTies(actor, "nwvb");
			iter.valid();
			iter.next())
		{
			if (this->pSenders()->active(iter.actor()))
			{
				this->lpNetwork->setTieValue(iter.actor(),
					actor,
					iter.value());
			}
		}

		// Update the numbers of structural ties to active actors, as one actor
		// becomes active now.

		for (IncidentTieIterator iter =
				this->lpData->pStructuralTieNetwork(this->period())->inTies(
					actor, "nwvc");
			iter.valid();
			iter.next())
		{
			this->lactiveStructuralTieCount[iter.actor()]++;
		}

		// The rates need to be recalculated.
		this->invalidateRates();
	}
}


/**
 * Updates the current network and other variables when an actor becomes
 * inactive.
 */
void NetworkVariable::actOnLeaver(const SimulationActorSet * pActorSet,
	int actor)
{
	DependentVariable::actOnLeaver(pActorSet, actor);

	if (pActorSet == this->pSenders())
	{
		// Remove the ties from the given actor.
		this->lpNetwork->clearOutTies(actor);

		// The rates need to be recalculated.
		this->invalidateRates();
	}

	if (pActorSet == this->pReceivers())
	{
		// Remove the ties to the given actor.
		this->lpNetwork->clearInTies(actor);

		// Update the numbers of structural ties to active actors, as one actor
		// becomes inactive now.

		for (IncidentTieIterator iter =
				this->lpData->pStructuralTieNetwork(this->period())->inTies(
					actor, "nwvd");
			iter.valid();
			iter.next())
		{
			this->lactiveStructuralTieCount[iter.actor()]--;
		}

		// The rates need to be recalculated.
		this->invalidateRates();
	}
}


/**
 * Sets leavers values back to the value at the start of the simulation.
 *
 */
void NetworkVariable::setLeaverBack(const SimulationActorSet * pActorSet,
	int actor)
{
	if (pActorSet == this->pSenders())
	{
		// Reset ties from the given actor to values at start

		for (int i = 0; i < this->m(); i++)
		{
			if (i != actor)
			{
				this->lpNetwork->setTieValue(actor,
					i,
					this->lpData->tieValue(actor, i, this->period()));
			}
		}
	}

	if (pActorSet == this->pReceivers())
	{
		for (int i = 0; i < this->n(); i++)
		{
			if (i != actor)
			{
				this->lpNetwork->setTieValue(i,
					actor,
					this->lpData->tieValue(i, actor, this->period()));
			}
		}
	}
}


// ----------------------------------------------------------------------------
// Section: Changing the network
// ----------------------------------------------------------------------------

/**
 * Returns if the given actor can change the current state of this variable,
 * namely, it is active and at least one of the tie variables to active
 * receivers is not structurally determined.
 */
bool NetworkVariable::canMakeChange(int actor) const
{
	bool rc = DependentVariable::canMakeChange(actor);

	if (rc)
	{
		int activeAlterCount =
			this->lpReceivers->activeActorCount();

		if (this->oneModeNetwork())
		{
			// No loops are possible in one mode networks
			activeAlterCount--;
		}

		rc &= this->lpSenders->active(actor) &&
			this->lactiveStructuralTieCount[actor] < activeAlterCount;
	}

	return rc;
}


/**
 * Simulates a change of the network according to the choice of the given
 * actor. First, the actor chooses the alter based on the evaluation and
 * endowment functions, and then the tie to the selected alter is flipped.
 * Used for MoM.
 */
void NetworkVariable::makeChange(int actor)
{
	int m;
	this->lego = actor;
	bool accept = true;
	int alter;

	this->successfulChange(true);

	if (this->symmetric() && this->networkModelTypeB())
	{
		if (this->calculateModelTypeBProbabilities())
		{
			accept = nextDouble() < this->lsymmetricProbability;

			if (this->pSimulation()->needScores())
			{
				this->accumulateSymmetricModelScores(this->lalter, accept);
			}
		}
		else
		{
			this->successfulChange(false);
			return;
		}
		alter = this->lalter;
// this->lalter is determined in calculateModelTypeBProbabilities()
	}
	else
	{
		this->calculateTieFlipProbabilities();

		if (this->oneModeNetwork())
		{
			m = this->m();
		}
		else
		{
			m = this->m() + 1;
		}
		if (this->stepType() != -1)
		{
			if (!lsettings[stepType()]->validate(lpNetwork)) {
				successfulChange(false);
				lsettings[stepType()]->terminateSetting(ego());
				return;
			}
		}

		alter = nextIntWithProbabilities(m,	this->lprobabilities);

		if (this->lnetworkModelTypeDoubleStep)
		{
			this->lalter = alter;
		}

//		if (this->stepType() > 1) {
//			if (this->lpNetworkCache->outTieExists(alter)) {
//				this->successfulChange(false);
//				return;
//			}
//		}
		// Siena 3 checks in the diagonal case, so I do too temporarily.
		//if (alter != actor && !this->lpNetworkCache->outTieExists(alter) &&
		//	this->pSimulation()->pModel()->modelType() == AAGREE)
		if (this->symmetric() &&
			this->networkModelType() == AAGREE &&
			!this->lpNetworkCache->outTieExists(alter))
		{
			this->checkAlterAgreement(alter);
			double value = nextDouble();
			accept = value < this->lsymmetricProbability;

			if (this->pSimulation()->needScores())
			{
				this->addAlterAgreementScores(accept);
			}
		}

		if (this->pSimulation()->needScores())
		{
			this->accumulateScores(alter);
		}
		if (this->pSimulation()->needDerivatives())
		{
			this->accumulateDerivatives(); // ABC
		}
	}
//	 NB  the probabilities in the reported chain are probably wrong for !accept
	if (this->pSimulation()->pModel()->needChain())
	{
		// add ministep to chain
		MiniStep * pMiniStep;
		if (accept)
		{
			pMiniStep =
				new NetworkChange(this->lpData, actor, alter,
					this->diagonalMiniStep(actor, alter));
		}
		else
		{
			pMiniStep =
				new NetworkChange(this->lpData, actor, alter, true);
		}
		if (this->pSimulation()->pModel()->needChangeContributions())
		{
			pMiniStep->changeContributions(lpChangeContribution);
		}
		this->pSimulation()->pChain()->insertBefore(pMiniStep,
			this->pSimulation()->pChain()->pLast());
		if (!this->symmetric() || !this->networkModelTypeB())
		{
			pMiniStep->logChoiceProbability(log(this->lprobabilities[alter]));
			if (this->symmetric() &&
				this->networkModelType() == AAGREE)
			{
				pMiniStep->logChoiceProbability(pMiniStep->
					logChoiceProbability() + log(this->lsymmetricProbability));
			}
		}
		else
		{
			double probability = this->lsymmetricProbability;
			if (!accept)
			{
				probability = 1 - probability;
			}
			pMiniStep->logChoiceProbability(log(this->lalterProbability) +
				log(probability));
		}
	}
	// Make a change if we have a real alter (other than the ego or
	// the dummy for bipartite networks)

	if (accept && ((!this->oneModeNetwork() && alter < this->m()) ||
			(this->oneModeNetwork() && this->lego != alter)))
	{
		int currentValue = this->lpNetwork->tieValue(this->lego, alter);

		// Update the distance from the observed data at the beginning of the
		// period. Ties missing at any of the endpoints of the period
		// don't contribute to the distance

		// If network is symmetric, changes are in steps of two, otherwise 1
		int change = 1;
		if (this->oneModeNetwork())
		{
			if ((dynamic_cast<const OneModeNetworkLongitudinalData *>
					(this->lpData))->symmetric())
			{
				change = 2;
			}
		}
		if (!this->lpData->missing(this->lego, alter, this->period()) &&
			!this->lpData->missing(this->lego, alter, this->period() + 1))
		{
			if (this->lpData->tieValue(this->lego, alter, this->period()) ==
				currentValue)
			{
				this->simulatedDistance(this->simulatedDistance() + change);
			}
			else
			{
				this->simulatedDistance(this->simulatedDistance() - change);
			}
		}

		this->lpNetwork->setTieValue(this->lego, alter, 1 - currentValue);

		if (this->oneModeNetwork())
		{
			const OneModeNetworkLongitudinalData * pData =
				dynamic_cast<const OneModeNetworkLongitudinalData *>(
					this->pData());

			if (pData->symmetric())
			{
				this->lpNetwork->setTieValue(alter,
					this->lego,
					1 - currentValue);
			}
		}
	}
	if (stepType() != -1) {
		lsettings[stepType()]->terminateSetting(ego());
	}
}


/**
 * This method does some preprocessing to speed up subsequent queries regarding
 * the specified (usually current) ego.
 */
void NetworkVariable::preprocessEgo(int ego)
{
	// Let the effects do their preprocessing.

	this->preprocessEgo(this->pEvaluationFunction(), ego);
	this->preprocessEgo(this->pEndowmentFunction(), ego);
	this->preprocessEgo(this->pCreationFunction(), ego);
}


/**
 * This method does some preprocessing for each effect of the given
 * function to speed up subsequent queries regarding
 * the specified (usually current) ego.
 */
void NetworkVariable::preprocessEgo(const Function * pFunction, int ego)
{
	for (unsigned i = 0; i < pFunction->rEffects().size(); i++)
	{
		NetworkEffect * pEffect =
			(NetworkEffect *) pFunction->rEffects()[i];
		pEffect->preprocessEgo(ego);
	}
}


/**
 * Determines the set of actors that are allowed to act as alters in the next
 * tie flip, and stores this information in <code>lpermitted</code>.
 */
void NetworkVariable::calculatePermissibleChanges()
{
	NetworkLongitudinalData * pData = (NetworkLongitudinalData *) this->pData();

	int m = this->m();
	for (int i = 0; i < m; ++i)
	{
		this->lpermitted[i] = false;
	}

	Setting* curSetting = 0;
	ITieIterator* iter = 0;
	if (this->stepType() != -1)
	{
		curSetting = lsettings[stepType()];
		iter = curSetting->getSteps();
		m = curSetting->getSize();
	}

	// These do not change during the loop below; they were evaluated for
	// every alter before (out-of-line calls).
	const bool settingsStep = this->stepType() > -1;
	const bool oneMode = this->oneModeNetwork();
	const bool withdrawalPermitted = !pData->upOnly(this->period());
	const bool creationPermitted = (!pData->downOnly(this->period())) &&
		this->lpNetwork->outDegree(this->lego) < pData->maxDegree();

  // Test each alter if a tie flip to that alter is permitted according to
  // upOnly/downOnly flags and the max degree.
	for (int ii = 0; ii < m; ii++)
	{
		int i = ii;
		if (settingsStep) {
			if (!iter->valid()) {
				throw logic_error("size of iterator != size setting");
			}
			i = iter->actor();
			iter->next();
		}

		if (this->lpNetworkCache->outTieExists(i))
		{
			this->lpermitted[i] = withdrawalPermitted;
		}
		else if (i != this->lego || !oneMode)
		{
			// for comparability with siena3 this is not checked:
			//	this->pSimulation()->active(this->pReceivers(), i)
			this->lpermitted[i] = creationPermitted;
		}
		else
		{
			// It is okay to not make any change at all
			this->lpermitted[i] = true;
		}
	}
	if (iter != 0) {
		delete iter;
	}

	// Prohibit the change of structural ties

	for (IncidentTieIterator structuralIter =
			 pData->pStructuralTieNetwork(this->period())->outTies(this->lego);
		 structuralIter.valid();
		 structuralIter.next())
	{
		this->lpermitted[structuralIter.actor()] = false;
	}

	// Run the filters that may forbid some more changes

	for (unsigned i = 0; i < this->lpermittedChangeFilters.size(); i++)
	{
		PermittedChangeFilter * pFilter = this->lpermittedChangeFilters[i];
		//	Rprintf(" about to filter %d %d\n ", i, this->lpermitted[10]);
		pFilter->filterPermittedChanges(this->lego, this->lpermitted);
		//Rprintf(" filtered %d %d\n ", i, this->lpermitted[10]);
	}

	// ensure that no change is a permitted change
	if (this->oneModeNetwork())
	{
		this->lpermitted[lego] = true;
	} else {
		this->lpermitted[m] = true;
	}

}


/**
 * For each alter, this method calculates the contribution of each evaluation,
 * endowment, and tie creation effect if a tie from the ego to this alter was
 * flipped.
 * These contributions are stored in arrays
 * <code>levaluationEffectContribution</code>,
 * <code>lendowmentEffectContribution</code>, and
 * <code>lcreationEffectContribution</code>.
 *
 * Computing only the alters near ego, per class of effect, was tried
 * (identical results, but 1-3% faster at n = 300 and slower at n = 50) and
 * removed; see dev/fastpath/README.md and dev/CHANGES_robert.md, section 18.
 */
void NetworkVariable::calculateTieFlipContributions()
{
	int evaluationEffectCount = this->pEvaluationFunction()->rEffects().size();
	int endowmentEffectCount = this->pEndowmentFunction()->rEffects().size();
	int creationEffectCount = this->pCreationFunction()->rEffects().size();
	const vector<Effect *> & rEvaluationEffects =
		this->pEvaluationFunction()->rEffects();
	const vector<Effect *> & rEndowmentEffects =
		this->pEndowmentFunction()->rEffects();
	const vector<Effect *> & rCreationEffects =
		this->pCreationFunction()->rEffects();
	bool twoModeNetwork = !this->oneModeNetwork();

	int m = this->m();
	int alter = 0;
	Setting* curSetting = 0;
	ITieIterator* permIter = 0;
	if (this->stepType() != -1)
	{
		curSetting = lsettings[stepType()];
		permIter = curSetting->getPermittedSteps();
		m = curSetting->getPermittedSize();
	}
	// Pass 1: visit the alters in the same order as before (all alters, or
	// the permitted steps of the setting), fill the NaN / 0 entries, and
	// collect the alters that need contributions from the effects.
	//   evaluation: permitted && (two-mode || alter != ego); the sign is
	//               reversed for tie withdrawals.
	//   endowment:  permitted && tie to alter exists (withdrawal); negated.
	//   creation:   permitted && no tie to alter && (two-mode || alter != ego).
	// Pass 2 (effect-major): each effect computes the contributions for all
	// its alters in one batched call. Each contribution is a function of the
	// current state only, so the values are exactly those of the previous
	// alter-major loop; only the order of the (independent) calls changes.

	int maxAlters = max(m, this->m()) + 1;
	if ((int) this->levaluationAlters.size() < maxAlters)
	{
		this->levaluationAlters.resize(maxAlters);
		this->lendowmentAlters.resize(maxAlters);
		this->lcreationAlters.resize(maxAlters);
		this->lcontributionBuffer.resize(maxAlters);
		this->ltieFlipLogits.resize(maxAlters);
		this->levaluationSigns.resize(maxAlters);
		this->levaluationLogits.resize(maxAlters);
	}
	double * logits = this->ltieFlipLogits.data();
	// The per-alter contribution rows are only read by accumulateScores,
	// accumulateDerivatives and the change-contribution path. Otherwise
	// (e.g. phase 2) only the logits are needed and the scattered stores
	// into the rows are skipped.
	const Model * pModel = this->pSimulation()->pModel();
	const bool storeContributions = this->pSimulation()->needScores() ||
		this->pSimulation()->needDerivatives() || pModel->needChangeContributions();
	int * evaluationAlters = this->levaluationAlters.data();
	int * endowmentAlters = this->lendowmentAlters.data();
	int * creationAlters = this->lcreationAlters.data();
	double * buffer = this->lcontributionBuffer.data();
	int evaluationAlterCount = 0;
	int endowmentAlterCount = 0;
	int creationAlterCount = 0;

	for (int alteri = 0; alteri < m; alteri++)
	{
		alter = alteri;

		if (permIter != 0)
		{
			if (!permIter->valid()) {
				delete permIter;
				throw logic_error(
					"permitted iter length != settings permitted size");
			}
			alter = permIter->actor();
			permIter->next();
		}

		// alter = ego for one-mode networks means no change.
		// alter = m for two-mode networks means no change.
		// No change, zero contribution; this is done at the end
		// of calculateTieFlipContributions.

		bool permitted = this->lpermitted[alter];
		bool outTie = this->lpNetworkCache->outTieExists(alter);
		bool notEgo = twoModeNetwork || alter != this->lego;

		if (permitted)
		{
			logits[alter] = 0;
		}

		if (permitted && notEgo)
		{
			this->levaluationSigns[evaluationAlterCount] = outTie ? -1.0 : 1.0;
			evaluationAlters[evaluationAlterCount++] = alter;
		}
		else if (!permitted && storeContributions)
		{
			for (int i = 0; i < evaluationEffectCount; i++)
			{
				this->levaluationEffectContribution[i][alter] = R_NaN;
			}
		}

		// The endowment effects have non-zero contributions on tie
		// withdrawals only. alter = ego is no change; dependent one-mode
		// networks do not permit loops, so outTie is false there anyway, and
		// notEgo only makes this explicit, as for the evaluation effects.
		if (outTie && permitted && notEgo)
		{
			endowmentAlters[endowmentAlterCount++] = alter;
		}
		else if (storeContributions)
		{
			double fill = permitted ? 0 : R_NaN;
			for (int i = 0; i < endowmentEffectCount; i++)
			{
				this->lendowmentEffectContribution[i][alter] = fill;
			}
		}

		// The tie creation effects have non-zero contributions on tie
		// creation only

		if (!outTie && permitted && notEgo)
		{
			creationAlters[creationAlterCount++] = alter;
		}
		else if (storeContributions)
		{
			double fill = permitted ? 0 : R_NaN;
			for (int i = 0; i < creationEffectCount; i++)
			{
				this->lcreationEffectContribution[i][alter] = fill;
			}
		}
	}
	if (permIter != 0) {
		delete permIter;
	}

	// The evaluation logits are accumulated in the contiguous array
	// evalLogits (index k) and copied to logits[alter] afterwards; the sign
	// of each alter (-1 for a withdrawal) was stored in pass 1. Every logit
	// is still 0 + p_1 c_1 + p_2 c_2 + ... in the order of the effects, with
	// -c computed as (-1.0) * c (exact), so the values are unchanged; the
	// loop is now branch-free and contiguous (vectorizable).
	const double * signs = this->levaluationSigns.data();
	double * evalLogits = this->levaluationLogits.data();
	for (int k = 0; k < evaluationAlterCount; k++)
	{
		evalLogits[k] = 0;
	}
	for (int i = 0; i < evaluationEffectCount; i++)
	{
		NetworkEffect * pEffect = (NetworkEffect *) rEvaluationEffects[i];
		const double parameter = pEffect->parameter();
		pEffect->calculateContributions(evaluationAlters,
			evaluationAlterCount, buffer);
		if (storeContributions)
		{
			for (int k = 0; k < evaluationAlterCount; k++)
			{
				// Tie withdrawals contribute in the opposite way
				double contribution = signs[k] * buffer[k];
				this->levaluationEffectContribution[i][evaluationAlters[k]] =
					contribution;
				evalLogits[k] += parameter * contribution;
			}
		}
		else
		{
			addSignedTerms(evalLogits, signs, buffer, evaluationAlterCount,
				parameter);
		}
	}
	for (int k = 0; k < evaluationAlterCount; k++)
	{
		logits[evaluationAlters[k]] = evalLogits[k];
	}

	for (int i = 0; i < endowmentEffectCount; i++)
	{
		NetworkEffect * pEffect = (NetworkEffect *) rEndowmentEffects[i];
		const double parameter = pEffect->parameter();
		pEffect->calculateContributions(endowmentAlters,
			endowmentAlterCount, buffer);
		for (int k = 0; k < endowmentAlterCount; k++)
		{
			int a = endowmentAlters[k];
			double contribution = -buffer[k];
			if (storeContributions)
			{
				this->lendowmentEffectContribution[i][a] = contribution;
			}
			logits[a] += parameter * contribution;
		}
	}

	for (int i = 0; i < creationEffectCount; i++)
	{
		NetworkEffect * pEffect = (NetworkEffect *) rCreationEffects[i];
		const double parameter = pEffect->parameter();
		pEffect->calculateContributions(creationAlters,
			creationAlterCount, buffer);
		for (int k = 0; k < creationAlterCount; k++)
		{
			int a = creationAlters[k];
			if (storeContributions)
			{
				this->lcreationEffectContribution[i][a] = buffer[k];
			}
			logits[a] += parameter * buffer[k];
		}
	}

	// need to initialise the no-effect option of alter = this->m() for
	// twomode networks

	if (twoModeNetwork)
	{
		for (int i = 0; i < evaluationEffectCount; i++)
		{
			this->levaluationEffectContribution[i][m] = 0;
		}

		for (int i = 0; i < endowmentEffectCount; i++)
		{
			this->lendowmentEffectContribution[i][m] = 0;
		}

		for (int i = 0; i < creationEffectCount; i++)
		{
			this->lcreationEffectContribution[i][m] = 0;
		}
	}
	else
	{
		for (int i = 0; i < evaluationEffectCount; i++)
		{
			this->levaluationEffectContribution[i][this->lego] = 0;
		}

		for (int i = 0; i < endowmentEffectCount; i++)
		{
			this->lendowmentEffectContribution[i][this->lego] = 0;
		}

		for (int i = 0; i < creationEffectCount; i++)
		{
			this->lcreationEffectContribution[i][this->lego] = 0;
		}
	}

}


/**
 * If Settings model, chooses the setting;
 * calculates the probability of each actor
 * for being chosen as alter for the next tie flip.
 */
void NetworkVariable::calculateTieFlipProbabilities(int onlyAlter)
{
	NetworkLongitudinalData * pData = (NetworkLongitudinalData *) this->pData();
	// If a settings model, decide what to do. Pre-store probabilities
	this->getStepType();
	if (stepType() > -1)
	{
		initializeSetting();
		this->lpNetworkCache->stepTypeSet(stepType());
	}
	this->preprocessEgo(this->lego);
	this->calculatePermissibleChanges();
	// TODO: check correctness
	if (this->stepType() != -1)
	{
		lsettings[stepType()]->initPermittedSteps(lpermitted);
		// if there is only one permissible change (ego) return
		if (!lsettings[stepType()]->validate(lpNetwork))
		{
			return;
		}
	}

	this->calculateTieFlipContributions();

	// Loop invariants, hoisted out of the per-alter loops below (these were
	// out-of-line accessor calls evaluated per alter and per effect).
	const vector<Effect *> & rEvaluationEffects =
		this->pEvaluationFunction()->rEffects();
	const vector<Effect *> & rEndowmentEffects =
		this->pEndowmentFunction()->rEffects();
	const vector<Effect *> & rCreationEffects =
		this->pCreationFunction()->rEffects();
	int evaluationEffectCount = rEvaluationEffects.size();
	int endowmentEffectCount = rEndowmentEffects.size();
	int creationEffectCount = rCreationEffects.size();
	const bool needChangeContributions =
		this->pSimulation()->pModel()->needChangeContributions();
	const int curStepType = this->stepType();
	const bool addUniversalOffset = (curStepType == 0) || (curStepType >= 2);

	if (needChangeContributions) {
		this->lpChangeContribution =
				new map<const EffectInfo *, vector<double> >();
// used to be  >[evaluationEffectCount+endowmentEffectCount+creationEffectCount];
		for (int i = 0; i < evaluationEffectCount; i++) {
			vector<double> vec(this->m(),0);
			this->lpChangeContribution->insert(make_pair(
						this->pEvaluationFunction()->rEffects()[i]->pEffectInfo(), vec));
		}
		for (int i = 0; i < endowmentEffectCount; i++)
		{
			vector<double> vec(this->m(),0);
			this->lpChangeContribution->insert(make_pair(
						this->pEndowmentFunction()->rEffects()[i]->pEffectInfo(), vec));
		}
		for (int i = 0; i < creationEffectCount; i++)
		{
			vector<double> vec(this->m(),0);
			this->lpChangeContribution->insert(make_pair(
						this->pCreationFunction()->rEffects()[i]->pEffectInfo(), vec));
		}
	}

	double total = 0;
	double maxValue = 0; // the maximum never can be less than 0
					// because there always is the no-change option
	int m = this->m(); // not this->m()+1 for two-mode network;
					// this is handled separately below
//	double primaryOffset = 0;

	Setting* curSetting = 0;
	ITieIterator* permIter = 0;
	if (this->stepType() != -1)
	{
		curSetting = lsettings[stepType()];
		permIter = curSetting->getPermittedSteps();
		m = curSetting->getPermittedSize();
		if (this->stepType() == 1)
		{
			int egoOutDegree = 0;
			egoOutDegree = this->lpNetwork->outDegree(this->lego);
			if (egoOutDegree > m)
			{
					throw std::runtime_error("outdegree > primary setting size");
			}
//			else if (egoOutDegree < m)
//			{
//				primaryOffset = -std::log(m - egoOutDegree);
//			}
		}
	}

	// calculate all contributions then subtract the largest to remove overflow
	int alter = 0;
	int sumPermitted = 0;
	for (int alteri = 0; alteri < m; alteri++)
	{
		alter = alteri;
		if (curSetting)
		{
			if (!permIter->valid())
			{
				throw std::runtime_error("permIter size differs from setting size");
			}
			alter = permIter->actor();
			permIter->next();
		}
		if (this->lpermitted[alter])
		{
			// Calculate the total contribution of all effects

			double contribution = 0;

			if (!needChangeContributions)
			{
				// Sum of parameter * contribution, accumulated per alter in
				// the same order (evaluation, then endowment or creation)
				// by calculateTieFlipContributions.
				contribution = this->ltieFlipLogits[alter];
				if (addUniversalOffset &&
					!this->lpNetworkCache->outTieExists(alter))
				{
					contribution += pData->universalOffset();
				}
			}
			else
			{
			double * const * evalContr = this->levaluationEffectContribution;
			for (int i = 0; i < evaluationEffectCount; i++)
			{
				Effect * pEffect = rEvaluationEffects[i];
				contribution += pEffect->parameter() * evalContr[i][alter];
				if (needChangeContributions)
				{
					(*this->lpChangeContribution)[pEffect->pEffectInfo()].at(alter) =
						evalContr[i][alter];
				}
			}

			if (this->lpNetworkCache->outTieExists(alter))
			{
				double * const * endowContr =
					this->lendowmentEffectContribution;
				for (int i = 0; i < endowmentEffectCount; i++)
				{
					Effect * pEffect = rEndowmentEffects[i];
					contribution += pEffect->parameter() * endowContr[i][alter];
					if (needChangeContributions)
					{
						(* this->lpChangeContribution)[pEffect->pEffectInfo()].at(alter) =
							endowContr[i][alter];
					}
				}
			}
			else
			{
				double * const * creatContr =
					this->lcreationEffectContribution;
				for (int i = 0; i < creationEffectCount; i++)
				{
					Effect * pEffect = rCreationEffects[i];
					contribution += pEffect->parameter() * creatContr[i][alter];
					if (needChangeContributions)
					{
						(* this->lpChangeContribution)[pEffect->pEffectInfo()].at(alter) =
							creatContr[i][alter];
					}
				}
//				for settings model:
				if (addUniversalOffset)
				{
					contribution += pData->universalOffset();
				}
//				else if (this->stepType() == 1)
//				{
//					contribution += primaryOffset;
//				}
			}
			}

			// The selection probability is the exponential of the total
			// contribution.
			this->lprobabilities[alter] = contribution;
			//	Rprintf("p1 %d %f \n", alter, contribution);
			sumPermitted++;
		}
		else
		{
			this->lprobabilities[alter] = R_NegInf;
		}
		maxValue = max(maxValue, this->lprobabilities[alter]);
	}

	if (permIter != 0)
	{
		permIter->reset();
	}

	if (curStepType == -1)
	{
		// all alters 0, ..., m - 1: the exponentials in one vectorized pass
		// (the values of fastExp; not permitted: exp(-inf) = 0), then the
		// sum in the order of the alters as before
		fastExpShifted(this->lprobabilities, m, maxValue);
		for (int a = 0; a < m; a++)
		{
			if (this->lpermitted[a])
			{
				total += this->lprobabilities[a];
			}
			else
			{
				this->lprobabilities[a] = 0;
			}
		}
	}
	else
	for (int alteri = 0; alteri < m; alteri++) {
		alter = alteri;

		if (!permIter->valid())
		{
			throw std::runtime_error("permitted iter length != settings permitted size");
		}
		alter = permIter->actor();
		permIter->next();

		if (this->lpermitted[alter])
		{
			this->lprobabilities[alter] -= 	maxValue;
			this->lprobabilities[alter] = fastExp(this->lprobabilities[alter]);
			total += this->lprobabilities[alter];
		}
		else
		{
			this->lprobabilities[alter] = 0;
		}
	}

	// reset m in case of settings
	m = this->m();
	if (!this->oneModeNetwork())
	{
		if (sumPermitted >= 2)
		{
			this->lprobabilities[m] = fastExp(-maxValue); // no-change option
			total += this->lprobabilities[m];
		}
		else
		{
			this->lprobabilities[m] = 1; // only the no-change option exists
			total = 1;
		}
		m++; // Watch out: this is meant only for the next normalization, keep
		     // this in mind if further statements are added to this procedure.
	}

	// delete iter
	if (permIter != 0)
	{
		permIter->reset();
	}

	// Normalize
	if (total > 0)
	{
		// multiply by the reciprocal instead of dividing per alter
		// (not bit-identical; differs in the last bit at most)
		const double reciprocalTotal = 1.0 / total;
		if (onlyAlter >= 0 && permIter == 0)
		{
			// Only one probability is needed (ML without scores): normalize
			// it as the loop below would, and leave the others.
			if (this->lpermitted[onlyAlter])
			{
				this->lprobabilities[onlyAlter] *= reciprocalTotal;
			}
			else
			{
				this->lprobabilities[onlyAlter] = 0;
			}
			return;
		}
		// this loop requires that permIter processes its entries in ascending order (which it does)
		for (int k = 0; k < m; k++)
		{
			if (permIter != 0) // settings model
			{
				if (permIter->valid())
				{
					if (k < permIter->actor())
					{
						lprobabilities[k] = 0;
					}
					else
					{
						lprobabilities[k] *= reciprocalTotal;
						permIter->next();
					}
				}
				else
				{
					lprobabilities[k] = 0;
				}
			} // else non-settings model
			else if (lpermitted[k])
			{
				this->lprobabilities[k] *= reciprocalTotal;
			}
			else
			{
				this->lprobabilities[k] = 0;
			}
		}
	}
	else
	{
		// (no Rprintf: this may run on a worker thread)
		if (permIter != 0)
		{
			delete permIter;
		}
		throw std::runtime_error(this->probabilityFailureMessage(total));
	}

	// delete iter
	if (permIter != 0) {
		delete permIter;
	}
}

/**
 * The message when the tie flip probabilities of the current ego are not
 * finite (calculateTieFlipProbabilities). The contributions of the effects
 * are computed again for the permitted alters (the state of the ego is still
 * set up), to name the effect responsible: a parameter that is not finite,
 * an effect whose contribution is not finite, or the effect with the largest
 * parameter * contribution (the exponential of more than about 700
 * overflows). Also lists the parameters of this variable that are largest
 * in absolute value.
 */
std::string NetworkVariable::probabilityFailureMessage(double total) const
{
	const char * types[3] = {"eval", "endow", "creation"};
	const vector<Effect *> * effects[3] = {
		&this->pEvaluationFunction()->rEffects(),
		&this->pEndowmentFunction()->rEffects(),
		&this->pCreationFunction()->rEffects()};

	// the permitted alters, as in calculateTieFlipContributions (all alters
	// without settings; the ego itself means no change)
	vector<int> alters;
	for (int a = 0; a < this->m(); a++)
	{
		if (this->lpermitted[a] && (!this->oneModeNetwork() || a != this->lego))
		{
			alters.push_back(a);
		}
	}

	string cause;
	string worstLabel;
	double worstValue = 0;
	vector<double> contributions(alters.size());
	vector<pair<double, string> > parameters;
	for (int t = 0; t < 3 && cause.empty(); t++)
	{
		for (Effect * pEffect : *effects[t])
		{
			double parameter = pEffect->parameter();
			string label = effectLabel(pEffect, types[t]);
			parameters.push_back(make_pair(parameter, label));
			if (!std::isfinite(parameter))
			{
				cause = "the parameter of effect " + label + " is " +
					numberText(parameter);
				break;
			}
			if (alters.empty())
			{
				continue;
			}
			((NetworkEffect *) pEffect)->calculateContributions(alters.data(),
				(int) alters.size(), contributions.data());
			for (unsigned k = 0; k < alters.size(); k++)
			{
				double c = contributions[k];
				if (!std::isfinite(c))
				{
					cause = "effect " + label + " gives " + numberText(c) +
						" for the tie to actor " + to_string(alters[k] + 1) +
						" (check its data and parameter, e.g. a covariate)";
					break;
				}
				if (std::fabs(parameter * c) > worstValue)
				{
					worstValue = std::fabs(parameter * c);
					worstLabel = label + " (parameter " + numberText(parameter) +
						", statistic " + numberText(c) + " for the tie to actor " +
						to_string(alters[k] + 1) + ")";
				}
			}
			if (!cause.empty())
			{
				break;
			}
		}
	}
	if (cause.empty())
	{
		// all terms finite: their sum overflowed (or the cause is elsewhere)
		cause = "parameter x statistic is too large; largest for " +
			(worstLabel.empty() ? string("no effect") : worstLabel);
	}

	// the largest parameters of this variable
	std::sort(parameters.begin(), parameters.end(),
		[](const pair<double, string> & a, const pair<double, string> & b)
		{
			double x = std::isfinite(a.first) ? std::fabs(a.first) : HUGE_VAL;
			double y = std::isfinite(b.first) ? std::fabs(b.first) : HUGE_VAL;
			return x > y;
		});
	string largest;
	for (unsigned i = 0; i < parameters.size() && i < 3; i++)
	{
		largest += (i ? ", " : "") + parameters[i].second + " " +
			numberText(parameters[i].first);
	}

	// (kept short: R truncates error messages at warning.length, 1000 by
	// default)
	return "\nNetwork '" + this->name() + "', actor " +
		to_string(this->lego + 1) + ", period " +
		to_string(this->period() + 1) +
		": the probabilities of the tie changes cannot be computed, because " +
		cause + ".\nUsually the estimation diverged: the data contain too "
		"little information about an effect (almost no variation, nearly the "
		"same as other effects, or its statistic at its minimum or maximum)."
		"\nLargest parameters now: " + largest + ".\nTry: remove this effect "
		"(or effects like it); start from a simpler model (prevAns); or a "
		"smaller firstg in sienaAlgorithmCreate.\n(total probability " +
		numberText(total) + ")";
}

/**
 * Updates the scores for effects according
 * to the current step in the simulation.
 */
void NetworkVariable::accumulateScores(int alter) const
{
	int m = this->m();
	int sumPermitted = 0;
	Setting* curSetting = 0;
	ITieIterator* permIter = 0;

	if (this->stepType() != -1)
	{
		curSetting = lsettings[stepType()];
		m = curSetting->getPermittedSize();
		sumPermitted = m;
		permIter = curSetting->getPermittedSteps();
	} else
	{
		if (!this->oneModeNetwork()) {
		m++;
	}
		if (alter >= m) {
			// no Rprintf: this may run on a worker thread
			throw std::runtime_error("alter too large (n = " +
				std::to_string(this->n()) + ", m = " + std::to_string(this->m()) +
				", alter = " + std::to_string(alter) + ")");
		}
	for (int h = 0; h < m; h++)
	{
		if (this->lpermitted[h]) sumPermitted++;
	}
	}
	if (sumPermitted <= 0)
	{
		throw std::runtime_error("nothing was permitted");
	}
	else if (sumPermitted >= 2)
		// if sumPermitted == 1, no contribution to scores
	{
		// Restructured (j-outer, effect-inner): the contribution rows
		// [j][.] are read sequentially, once per alter, instead of once per
		// effect with a stride. For every effect the subtractions happen in
		// the same order of j as before, so the scores are identical.
		const vector<Effect *> & rEvaluationEffects =
			this->pEvaluationFunction()->rEffects();
		const vector<Effect *> & rEndowmentEffects =
			this->pEndowmentFunction()->rEffects();
		const vector<Effect *> & rCreationEffects =
			this->pCreationFunction()->rEffects();
		int evaluationEffectCount = rEvaluationEffects.size();
		int endowmentEffectCount = rEndowmentEffects.size();
		int creationEffectCount = rCreationEffects.size();

		// three parts of one reused buffer (was: three vectors per call)
		this->lscoreBuffer.assign(evaluationEffectCount +
			endowmentEffectCount + creationEffectCount, 0.0);
		double * evaluationScores = this->lscoreBuffer.data();
		double * endowmentScores = evaluationScores + evaluationEffectCount;
		double * creationScores = endowmentScores + endowmentEffectCount;

		for (int i = 0; i < evaluationEffectCount; i++)
		{
			double score = this->levaluationEffectContribution[i][alter];
			if (R_IsNaN(score))
			{
				throw std::runtime_error(nanScoreMessage("nan score 41", i,
					this->lego, alter, m));
			}
			evaluationScores[i] = score;
		}
		// For two-mode networks alter m() is the no-change option, which has
		// no tie; the cache has only m() entries (it was read past its end).
		int realAlters = this->m();
		if (alter < realAlters && this->lpNetworkCache->outTieExists(alter))
		{
			for (int i = 0; i < endowmentEffectCount; i++)
			{
				endowmentScores[i] += this->lendowmentEffectContribution[i][alter];
			}
		}
		else
		{
			for (int i = 0; i < creationEffectCount; i++)
			{
				creationScores[i] += this->lcreationEffectContribution[i][alter];
			}
		}

		if (curSetting) {
			permIter->reset();
		}

		// subtract the expectation (sum over all permitted alters).
		// First the permitted alters in the order of the iteration (all
		// alters, or the permitted steps of the setting), and those with and
		// without an out-tie; then per effect (contiguous [effect][alter]
		// arrays) the subtractions in that same order of the alters, so each
		// score gets exactly the operations of the former alter-outer loop.
		this->lscoreAlters.resize(m);
		this->lscoreTieAlters.resize(m);
		this->lscoreNoTieAlters.resize(m);
		int * alters = this->lscoreAlters.data();
		int * tieAlters = this->lscoreTieAlters.data();
		int * noTieAlters = this->lscoreNoTieAlters.data();
		int alterCount = 0;
		int tieAlterCount = 0;
		int noTieAlterCount = 0;
		for (int alteri = 0; alteri < m; alteri++)
		{
			int j = alteri;
			if (permIter)
			{
				if (!permIter->valid())
				{
					throw std::runtime_error("iterator not valid");
				}
				j = permIter->actor();
				permIter->next();
			}
			if (!this->lpermitted[j])
			{
				continue;
			}
			alters[alterCount++] = j;
			if (j < realAlters && this->lpNetworkCache->outTieExists(j))
			{
				tieAlters[tieAlterCount++] = j;
			}
			else
			{
				noTieAlters[noTieAlterCount++] = j;
			}
		}
		const double * probabilities = this->lprobabilities;
		subtractExpectations(this->levaluationEffectContribution,
			evaluationEffectCount, alters, alterCount, probabilities,
			evaluationScores);
		subtractExpectations(this->lendowmentEffectContribution,
			endowmentEffectCount, tieAlters, tieAlterCount, probabilities,
			endowmentScores);
		subtractExpectations(this->lcreationEffectContribution,
			creationEffectCount, noTieAlters, noTieAlterCount, probabilities,
			creationScores);

		for (int i = 0; i < evaluationEffectCount; i++)
		{
			if (R_IsNaN(evaluationScores[i]))
			{
				throw std::runtime_error(nanScoreMessage("nan score 1", i,
					this->lego, alter, m));
			}
			const EffectInfo * pInfo = rEvaluationEffects[i]->pEffectInfo();
			double current = this->pSimulation()->score(pInfo);
			if (R_IsNaN(current))
			{
				throw std::runtime_error(nanScoreMessage("nan score 0", i,
					this->lego, alter, m));
			}
			this->pSimulation()->score(pInfo, current + evaluationScores[i]);
		}
		for (int i = 0; i < endowmentEffectCount; i++)
		{
			const EffectInfo * pInfo = rEndowmentEffects[i]->pEffectInfo();
			this->pSimulation()->score(pInfo,
				this->pSimulation()->score(pInfo) + endowmentScores[i]);
		}
		for (int i = 0; i < creationEffectCount; i++)
		{
			const EffectInfo * pInfo = rCreationEffects[i]->pEffectInfo();
			this->pSimulation()->score(pInfo,
				this->pSimulation()->score(pInfo) + creationScores[i]);
		}
	}
	if (permIter != 0)
	{
		delete permIter;
	}
}


// ----------------------------------------------------------------------------
// Section: symmetric networks methods
// ----------------------------------------------------------------------------

/**
 * Checks whether the alter would like to create the proposed link to the
 * current ego.
 */
void NetworkVariable::checkAlterAgreement(int alter)
{
	this->pSimulation()->pCache()->initialize(alter);
	this->preprocessEgo(alter);

	this->calculateSymmetricTieFlipContributions(this->lego, 1);

	this->calculateSymmetricTieFlipProbabilities(this->lego, 1, true);

	double probability = 0;
	double logprob = this->lsymmetricProbabilities[1];

	if (logprob > 0)
	{
		probability = 1.0 / (1.0 + exp(-logprob));
	}
	else
	{
		probability = exp(logprob);
		probability = probability / (1.0 + probability);
	}

	this->lsymmetricProbability = probability;
}

/**
 * Updates the scores for evaluation and endowment function effects according
 * to the current step in the simulation.
 */
void NetworkVariable::addAlterAgreementScores(bool accept)
{
	double probability = this->lsymmetricProbability;
	if (accept)
	{
		probability = 1 - probability;
	}

	for (unsigned i = 0;
		 i < this->pEvaluationFunction()->rEffects().size();
		 i++)
	{
		Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];

		double score = this->lsymmetricEvaluationEffectContribution[1][i]
			* probability;

		if (!accept)
		{
 			score = -1 * score;
 		}
		this->pSimulation()->score(pEffect->pEffectInfo(),
			this->pSimulation()->score(pEffect->pEffectInfo()) + score);
	}
	for (unsigned i = 0;
		 i < this->pEndowmentFunction()->rEffects().size();
		 i++)
	{
		Effect * pEffect = this->pEndowmentFunction()->rEffects()[i];

		double score = 0;

		if (this->lpNetworkCache->outTieExists(this->lego))
		{
			score = this->lsymmetricEndowmentEffectContribution[1][i]
				* probability;
		}
		if (!accept)
 		{
 			score = -1 * score;
 		}

		this->pSimulation()->score(pEffect->pEffectInfo(),
			this->pSimulation()->score(pEffect->pEffectInfo()) + score);
	}

	for (unsigned i = 0;
		i < this->pCreationFunction()->rEffects().size();
		i++)
	{
		Effect * pEffect = this->pCreationFunction()->rEffects()[i];

		double score = 0;

		if (!this->lpNetworkCache->outTieExists(this->lego))
		{
			score = this->lsymmetricCreationEffectContribution[1][i]
				* probability;
		}

		if (!accept)
 		{
 			score = -score;
 		}

		this->pSimulation()->score(pEffect->pEffectInfo(),
			this->pSimulation()->score(pEffect->pEffectInfo()) + score);
	}
}
/**
 * Updates the scores for evaluation and endowment function effects according
 * to the current step in the simulation.
 */

void NetworkVariable::accumulateSymmetricModelScores(int alter, bool accept)
{
	double score = 0;
	double prEgo = 0;
	double prAlter = 0;
	double prSum = 0;

	switch(this->networkModelType())
	{
	case BFORCE:
		prEgo = this->lsymmetricProbabilities[0];
		for (unsigned i = 0;
			 i < this->pEvaluationFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];
			if (accept)
			{
				score = this->lsymmetricEvaluationEffectContribution[0][i]
					* (1 - prEgo);
			}
			else
			{
				score = -1 * this->lsymmetricEvaluationEffectContribution[0][i]
					* prEgo;
			}
			this->pSimulation()->score(pEffect->pEffectInfo(),
				this->pSimulation()->score(pEffect->pEffectInfo()) + score);
		}

		for (unsigned i = 0;
			 i < this->pEndowmentFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEndowmentFunction()->rEffects()[i];

			if (this->lpNetworkCache->outTieExists(alter))
			{
				if (accept)
				{
					score =
						this->lsymmetricEndowmentEffectContribution[0][i]
						* (1 - prEgo);
				}
				else
				{
					score =  -1  * prEgo *
						this->lsymmetricEndowmentEffectContribution[0][i];
				}
				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) + score);
			}
		}

		for (unsigned i = 0;
			 i < this->pCreationFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pCreationFunction()->rEffects()[i];

			if (!this->lpNetworkCache->outTieExists(alter))
			{
				if (accept)
				{
					score =
						this->lsymmetricCreationEffectContribution[0][i] *
						(1 - prEgo);
				}
				else
				{
					score =  -prEgo *
						this->lsymmetricCreationEffectContribution[0][i];
				}
				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) + score);
			}
		}

		break;

	case BAGREE:
		prEgo = this->lsymmetricProbabilities[0];
		prAlter = this->lsymmetricProbabilities[1];

		for (unsigned i = 0;
			 i < this->pEvaluationFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];
			if (!this->lpNetworkCache->outTieExists(alter))
			{
				if (accept)
				{
					score = this->lsymmetricEvaluationEffectContribution[0][i]
						* (1 - prEgo)  +
						this->lsymmetricEvaluationEffectContribution[1][i]
						* (1 - prAlter);
				}
				else
				{
					score =  -1  * prAlter * prEgo * ((1 - prEgo) *
						this->lsymmetricEvaluationEffectContribution[0][i] +
							(1 - prAlter) *
						this->lsymmetricEvaluationEffectContribution[1][i]) /
						(1 - prEgo * prAlter);
				}
			}
			else
			{
				if (accept)
				{
					score = (1 - prEgo) * (1 - prAlter) *
						(this->lsymmetricEvaluationEffectContribution[0][i]
							* prEgo +
							this->lsymmetricEvaluationEffectContribution[1][i]
							* prAlter) /
						(prEgo + prAlter - prEgo * prAlter);
				}
				else
				{
					score = -1 *
						((this->lsymmetricEvaluationEffectContribution[0][i]
							* prEgo) +
							(this->lsymmetricEvaluationEffectContribution[1][i]
								* prAlter));
				}
			}

			this->pSimulation()->score(pEffect->pEffectInfo(),
				this->pSimulation()->score(pEffect->pEffectInfo()) + score);
		}

		for (unsigned i = 0;
			 i < this->pEndowmentFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEndowmentFunction()->rEffects()[i];

			if (this->lpNetworkCache->outTieExists(alter))
			{
				if (accept)
				{
					score = (1 - prEgo) * (1 - prAlter) *
						(this->lsymmetricEndowmentEffectContribution[0][i]
							* prEgo + this->
							lsymmetricEndowmentEffectContribution[1][i]
							* prAlter) /
						(prEgo + prAlter - prEgo * prAlter);
				}
				else
				{
					score = -1 *
						((this->lsymmetricEndowmentEffectContribution[0][i]
							* prEgo) + (this->
								lsymmetricEndowmentEffectContribution[1][i]
								* prAlter));
				}

				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) + score);
			}
		}

		for (unsigned i = 0;
			 i < this->pCreationFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pCreationFunction()->rEffects()[i];

			if (!this->lpNetworkCache->outTieExists(alter))
			{
				if (accept)
				{
					score = (1 - prEgo) * (1 - prAlter) *
						(this->lsymmetricCreationEffectContribution[0][i] *
							prEgo +
							this->lsymmetricCreationEffectContribution[1][i] *
							prAlter) /
						(prEgo + prAlter - prEgo * prAlter);
				}
				else
				{
					score = -1 *
						(this->lsymmetricCreationEffectContribution[0][i] *
							prEgo +
							this->lsymmetricCreationEffectContribution[1][i] *
							prAlter);
				}
				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) + score);
			}

		}

		break;
	case BJOINT:

		prEgo = this->lsymmetricProbabilities[0];
		prAlter = this->lsymmetricProbabilities[1];
		prSum = prEgo + prAlter;
		if (prSum > 0)
		{
			prSum = 1.0 / (1.0 + exp(-prSum));
		}
		else
		{
			prSum = exp(prSum);
			prSum = prSum / (1.0 + prSum);
		}
		if (!accept)
		{
			prSum = 1.0 - prSum;
		}
		for (unsigned i = 0;
			 i < this->pEvaluationFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];
			score =  (1 - prSum) *
				(this->lsymmetricEvaluationEffectContribution[0][i] +
					this->lsymmetricEvaluationEffectContribution[1][i]);

			if (!accept)
			{
				score = -1 * score;
			}

			this->pSimulation()->score(pEffect->pEffectInfo(),
				this->pSimulation()->score(pEffect->pEffectInfo()) + score);
		}

		for (unsigned i = 0;
			 i < this->pEndowmentFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEndowmentFunction()->rEffects()[i];

			if (this->lpNetworkCache->outTieExists(alter))
			{
				score = (1.0 - prSum) *
					(this->lsymmetricEndowmentEffectContribution[0][i] +
						this->lsymmetricEndowmentEffectContribution[1][i]);

				if (!accept)
				{
					score = -1 * score;
				}
				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) + score);
			}
		}

		if (!this->lpNetworkCache->outTieExists(alter))
		{
			for (unsigned i = 0;
				 i < this->pCreationFunction()->rEffects().size();
				 i++)
			{
				Effect * pEffect = this->pCreationFunction()->rEffects()[i];

				score = (1 - prSum) *
					(this->lsymmetricCreationEffectContribution[0][i] +
						this->lsymmetricCreationEffectContribution[1][i]);

				if (!accept)
				{
					score = -score;
				}

				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) +
						score);
			}
		}

		break;

	case NORMAL:
	case AFORCE:
	case AAGREE:
	case DOUBLESTEP25:
	case DOUBLESTEP50:
	case DOUBLESTEP75:
	case DOUBLESTEP100:
	case NETCONTEMP:
	case NOTUSED:
		break;
	}
}

/**
 * For the given alter, this method calculates the contribution of each
 * effect if a tie from the ego to the alter
 * was flipped. These contributions are stored in arrays
 * <code>lsymmetricEvaluationEffectContribution</code>,
 * <code>lsymmetricEndowmentEffectContribution</code>, and
 * <code>lsymmetricCreationEffectContribution</code>. The first entry of the
 * array is for the ego effects, the second for the alter, controlled by the
 * integer parameter sub (0 or 1), as we need to do it both ways round.
 * Always permitted, never bipartite. Since always permitted we don't need
 * nan's to indicate not permitted.
 */
void NetworkVariable::calculateSymmetricTieFlipContributions(int alter,
int sub)
{
	int evaluationEffectCount = this->pEvaluationFunction()->rEffects().size();
	int endowmentEffectCount = this->pEndowmentFunction()->rEffects().size();
	int creationEffectCount = this->pCreationFunction()->rEffects().size();
	const vector<Effect *> & rEvaluationEffects =
		this->pEvaluationFunction()->rEffects();
	const vector<Effect *> & rEndowmentEffects =
		this->pEndowmentFunction()->rEffects();
	const vector<Effect *> & rCreationEffects =
		this->pCreationFunction()->rEffects();

	for (int i = 0; i < evaluationEffectCount; i++)
	{
		NetworkEffect * pEffect =
			(NetworkEffect *) rEvaluationEffects[i];
		double contribution =
			pEffect->calculateContribution(alter);

		// Tie withdrawals contribute in the opposite way

		if (this->lpNetworkCache->outTieExists(alter))
 		{
 			contribution = -contribution;
 		}
		this->lsymmetricEvaluationEffectContribution[sub][i] = contribution;
	}

	// The endowment effects have non-zero contributions on tie
	// withdrawals only. The opposite is true for tie creation effects.

	if (this->lpNetworkCache->outTieExists(alter) )
	{
		for (int i = 0; i < endowmentEffectCount; i++)
		{
			NetworkEffect * pEffect =
				(NetworkEffect *) rEndowmentEffects[i];
			this->lsymmetricEndowmentEffectContribution[sub][i] =
				-pEffect->calculateContribution(alter);
		}

		for (int i = 0; i < creationEffectCount; i++)
		{
			this->lsymmetricCreationEffectContribution[sub][i] = 0;
		}
	}
	else
	{
		for (int i = 0; i < creationEffectCount; i++)
		{
			NetworkEffect * pEffect =
				(NetworkEffect *) rCreationEffects[i];
			this->lsymmetricCreationEffectContribution[sub][i] =
				pEffect->calculateContribution(alter);
		}

		for (int i = 0; i < endowmentEffectCount; i++)
		{
			this->lsymmetricEndowmentEffectContribution[sub][i] = 0;
		}
	}

}

/**
 * Calculates the linear combinations which will be used to create the
 * probabilities of accepting change for symmetric networks.
 */
void NetworkVariable::calculateSymmetricTieFlipProbabilities(int alter,
													int sub, bool aagree)
{
	NetworkLongitudinalData * pData = (NetworkLongitudinalData *) this->pData();
	int evaluationEffectCount = this->pEvaluationFunction()->rEffects().size();
	int endowmentEffectCount = this->pEndowmentFunction()->rEffects().size();
	int creationEffectCount = this->pCreationFunction()->rEffects().size();

	// Calculate the total contribution of all effects

	double contribution = 0;

	for (int i = 0; i < evaluationEffectCount; i++)
	{
		Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];
		contribution +=
			pEffect->parameter() *
			this->lsymmetricEvaluationEffectContribution[sub][i];
	}

	if (this->lpNetworkCache->outTieExists(alter))
	{
		for (int i = 0; i < endowmentEffectCount; i++)
		{
			Effect * pEffect =
				this->pEndowmentFunction()->rEffects()[i];
			contribution +=
				pEffect->parameter() *
				this->lsymmetricEndowmentEffectContribution[sub][i];
		}
	}
	else
	{

		for (int i = 0; i < creationEffectCount; i++)
		{
			Effect * pEffect = this->pCreationFunction()->rEffects()[i];
			contribution +=
				pEffect->parameter() *
					this->lsymmetricCreationEffectContribution[sub][i];
		}
	}

	if (aagree && (sub==1))
	{
		this->lsymmetricProbabilities[sub] = contribution +
										pData->universalOffset();
	}
	else
	{
		this->lsymmetricProbabilities[sub] = contribution;
	}
}
/**
 * Proposes and calculates probabilities for change.
 * Used for symmetric networks with model types beginning with B only.
 */
bool NetworkVariable::calculateModelTypeBProbabilities()
{
	this->preprocessEgo(this->lego);
	this->calculatePermissibleChanges();

	// choose alter
	int alter = this->lego;

	vector<double> cumulativeRates(this->n());

	int numberPermitted = 0;
	for (int i = 0; i < this->n(); i++)
	{
		if (this->lpermitted[i] && i != this->lego)
		{
			numberPermitted++;
		}
		cumulativeRates[i] = this->rate(i);
		if (i > 0)
		{
			cumulativeRates[i] += cumulativeRates[i - 1];
		}

    }

	// The loop below redraws until alter != ego. If no actor other than ego
	// has a positive rate it could never end; then no alter is chosen
	// (handled as "no change" below). In all other cases the random draws
	// are exactly as before.
	double otherRates = cumulativeRates[this->n() - 1] - this->rate(this->lego);
	if (numberPermitted > 1 && otherRates > 0)
	{
		while (alter == this->lego)
		{
			alter = nextIntWithCumulativeProbabilities(this->n(),
				cumulativeRates.data());
		}
	}

	this->lalterProbability = this->rate(alter) / cumulativeRates[this->n() - 1];

	this->lalter = alter;
//	Rprintf("net ego %d alter %d\n",this->lego, this->lalter);

	if (numberPermitted == 0 ||  (!this->lpermitted[alter]) ||
		alter == this->lego)
	{
		return false;
	}

	// calculate the probabilities

	double probability = 0;
	double sumValue = 0;
	this->pSimulation()->pCache()->initialize(alter);
	this->preprocessEgo(alter);
	this->calculateSymmetricTieFlipContributions(this->lego, 1);
	this->calculateSymmetricTieFlipProbabilities(this->lego, 1, false);

	this->pSimulation()->pCache()->initialize(this->lego);
	this->preprocessEgo(this->lego);
	this->calculateSymmetricTieFlipContributions(alter, 0);
	this->calculateSymmetricTieFlipProbabilities(alter, 0, false);
	switch(this->networkModelType())
	{
	case BFORCE:
		if (this->lsymmetricProbabilities[0] > 0)
		{
			probability = 1.0 / ( 1.0 + exp(-this->lsymmetricProbabilities[0]));
		}
		else
		{
			probability = exp(this->lsymmetricProbabilities[0]);
			probability = probability / (1.0 + probability);
		}
		this->lsymmetricProbabilities[0] = probability;
		break;

	case BAGREE:
		if (this->lsymmetricProbabilities[0] > 0)
		{
			probability = 1.0 / (1.0 + exp(-this->lsymmetricProbabilities[0]));
		}
		else
		{
			probability = exp(this->lsymmetricProbabilities[0]);
			probability = probability / (1.0 + probability);
		}
		this->lsymmetricProbabilities[0] = probability;

		if (this->lsymmetricProbabilities[1] > 0)
		{
			probability = 1.0 / (1.0 + exp(this->lsymmetricProbabilities[1]));

		}
		else
		{
			probability = exp(this->lsymmetricProbabilities[1]);
			probability = probability / (1.0 + probability);
		}
		this->lsymmetricProbabilities[1] = probability;

		if (!this->lpNetworkCache->outTieExists(alter))
		{
			probability = this->lsymmetricProbabilities[0] *
				this->lsymmetricProbabilities[1];
		}
		else
		{
			probability = this->lsymmetricProbabilities[0] +
				this->lsymmetricProbabilities[1] -
				this->lsymmetricProbabilities[0] *
				this->lsymmetricProbabilities[1];
		}
		break;

	case BJOINT:
		sumValue = this->lsymmetricProbabilities[0] +
			this->lsymmetricProbabilities[1];
		if (sumValue > 0)
		{
			probability = 1.0 / (1.0 + exp(-this->lsymmetricProbabilities[0] -
					this->lsymmetricProbabilities[1]));
		}
		else
		{
			probability = exp(this->lsymmetricProbabilities[0] +
				this->lsymmetricProbabilities[1]);
			probability = probability / (1.0 + probability);
		}
		break;

	case NORMAL:
	case AFORCE:
	case AAGREE:
	case NOTUSED:
	case DOUBLESTEP25:
	case DOUBLESTEP50:
	case DOUBLESTEP75:
	case DOUBLESTEP100:
	case NETCONTEMP:
		break;
	}

	this->lsymmetricProbability = probability;

	return true;
	// accept = nextDouble() < probability;

	// if (this->pSimulation()->needScores())
	// {
	// 	this->accumulateSymmetricModelScores(alter, accept);
	// }

	// return accept;
}

// ----------------------------------------------------------------------------
// Section: Maximum likelihood related methods
// ----------------------------------------------------------------------------

/**
 * Calculates the probability of the given ministep assuming that the
 * ego of the ministep will change this variable.
 */
double NetworkVariable::probability(MiniStep * pMiniStep)
{
	if (this->objectiveRate() && !this->pSimulation()->needScores() &&
		!this->pSimulation()->needDerivatives())
	{
		// The sum over all alters follows from the value that was calculated
		// for the rate, so that one alter is sufficient.
		const int ego = pMiniStep->ego();
		const int alter = static_cast<NetworkChange *>(pMiniStep)->alter();
		double value = 0;
		double logit = 0;
		if (this->currentLogMeanExpObjective(ego, &value) &&
			this->tieFlipLogits(ego, &alter, 1, &logit))
		{
			return fastExp(logit - value) / this->n();
		}
	}

	// Initialize the cache object for the current ego
	this->pSimulation()->pCache()->initialize(pMiniStep->ego());

	NetworkChange * pNetworkChange =
		static_cast<NetworkChange *>(pMiniStep);
	this->lego = pNetworkChange->ego();
	if (this->symmetric() && this->networkModelTypeB())
	{
		this->calculateModelTypeBProbabilities();
		if (this->pSimulation()->needScores())
		{
			this->accumulateSymmetricModelScores(pNetworkChange->alter(),
				!pNetworkChange->diagonal());
		}
		// TODO no derivatives for symmetric models yet
		// if (this->pSimulation()->needDerivatives())
		// {
		// 	this->accumulateDerivatives();
		// }
	}
	else
	{
		const bool scores = this->pSimulation()->needScores();
		const bool derivatives = this->pSimulation()->needDerivatives();
		// without scores and derivatives only the probability of this alter
		// is used
		this->calculateTieFlipProbabilities(scores || derivatives ? -1 :
			pNetworkChange->alter());
		if (scores)
		{
			this->accumulateScores(pNetworkChange->alter());
		}
		if (derivatives)
		{
			this->accumulateDerivatives();
		}
	}
	return this->lprobabilities[pNetworkChange->alter()];
}

/**
 * Returns the modification count of the network.
 */
int NetworkVariable::modificationCount() const
{
	return this->lpNetwork->modificationCount();
}

/**
 * See DependentVariable::logMeanExpObjective. The options are the tie flips
 * to all m() alters and "no change": m() options for one-mode networks, where
 * the alter that equals the ego stands for "no change", and m() + 1 options
 * for two-mode networks.
 */
double NetworkVariable::logMeanExpObjective(int actor, double * gradient,
	double * hessian)
{
	this->pSimulation()->pCache()->initialize(actor);
	this->lego = actor;
	this->getStepType();
	this->preprocessEgo(actor);
	this->calculatePermissibleChanges();
	this->calculateTieFlipContributions();

	const int m = this->m();
	const bool oneMode = this->oneModeNetwork();
	this->lobjectiveProbabilities.resize(m);
	double * probabilities = this->lobjectiveProbabilities.data();
	double maxValue = 0; // "no change" is always an option
	for (int alter = 0; alter < m; alter++)
	{
		probabilities[alter] = this->lpermitted[alter] ?
			this->ltieFlipLogits[alter] : R_NegInf;
		maxValue = max(maxValue, probabilities[alter]);
	}
	fastExpShifted(probabilities, m, maxValue);
	double total = oneMode ? 0 : fastExp(-maxValue);
	for (int alter = 0; alter < m; alter++)
	{
		if (!this->lpermitted[alter])
		{
			probabilities[alter] = 0;
		}
		total += probabilities[alter];
	}
	if (!(total > 0) || !std::isfinite(total) || !std::isfinite(maxValue))
	{
		throw std::runtime_error(this->probabilityFailureMessage(total));
	}
	if (gradient)
	{
		double * const * contributions[3] = {
			this->levaluationEffectContribution,
			this->lendowmentEffectContribution,
			this->lcreationEffectContribution};
		const int counts[3] = {
			(int) this->pEvaluationFunction()->rEffects().size(),
			(int) this->pEndowmentFunction()->rEffects().size(),
			(int) this->pCreationFunction()->rEffects().size()};
		int k = 0;
		for (int t = 0; t < 3; t++)
		{
			for (int i = 0; i < counts[t]; i++, k++)
			{
				const double * contribution = contributions[t][i];
				double sum = 0;
				for (int alter = 0; alter < m; alter++)
				{
					// not permitted: the contribution is NaN
					if (this->lpermitted[alter])
					{
						sum += probabilities[alter] * contribution[alter];
					}
				}
				gradient[k] = sum / total;
			}
		}
		if (hessian)
		{
			std::vector<const double *> all;
			for (int t = 0; t < 3; t++)
			{
				all.insert(all.end(), contributions[t],
					contributions[t] + counts[t]);
			}
			for (int k = 0; k < (int) all.size(); k++)
			{
				for (int l = 0; l <= k; l++)
				{
					double sum = 0;
					for (int alter = 0; alter < m; alter++)
					{
						if (this->lpermitted[alter])
						{
							sum += probabilities[alter] * all[k][alter] *
								all[l][alter];
						}
					}
					const double value = sum / total - gradient[k] * gradient[l];
					hessian[k * all.size() + l] = value;
					hessian[l * all.size() + k] = value;
				}
			}
		}
	}
	return maxValue + log(total) - log((double) (oneMode ? m : m + 1));
}

/**
 * See DependentVariable::stateHash. The code of a tie is included if the tie
 * exists; so for each changed tie its code is toggled.
 */
unsigned long long NetworkVariable::stateHash()
{
	const int count = this->lpNetwork->modificationCount();
	if (count == this->lhashModificationCount)
	{
		return this->ltieHash;
	}
	std::vector<std::pair<int, int> > changes;
	const bool recent = this->lhashModificationCount >= 0 &&
		this->lpNetwork->changesSince(this->lhashModificationCount, &changes);
	if (!recent)
	{
		changes.clear();
		this->ltieHash = 0;
		this->lactorHashes.assign(max(this->n(), this->m()), 0);
		for (TieIterator iter = this->lpNetwork->ties(); iter.valid();
			iter.next())
		{
			changes.push_back(std::make_pair(iter.ego(), iter.alter()));
		}
	}
	for (const std::pair<int, int> & rTie : changes)
	{
		const unsigned long long code = hashCode(
			((unsigned long long) rTie.first << 32) + rTie.second);
		this->ltieHash ^= code;
		this->lactorHashes[rTie.first] ^= code;
		this->lactorHashes[rTie.second] ^= code;
	}
	this->lhashModificationCount = count;
	return this->ltieHash;
}

/**
 * See DependentVariable::localStateHash. If all effects are local, V_i depends
 * on the ties of the actor and of the actors with a tie to or from the actor;
 * see affectedActors.
 */
unsigned long long NetworkVariable::localStateHash(int actor) const
{
	if (this->lallEffectsLocal != 1)
	{
		return this->ltieHash;
	}
	unsigned long long code = hashCode(this->lactorHashes[actor] + actor);
	for (IncidentTieIterator iter = this->lpNetwork->outTies(actor);
		iter.valid(); iter.next())
	{
		code += hashCode(this->lactorHashes[iter.actor()] + iter.actor());
	}
	for (IncidentTieIterator iter = this->lpNetwork->inTies(actor);
		iter.valid(); iter.next())
	{
		code += hashCode(this->lactorHashes[iter.actor()] + iter.actor());
	}
	return code;
}

/**
 * See DependentVariable::affectedActors. If all effects are local, these are
 * the senders and receivers of the changed ties and the actors with a tie to
 * or from these. (A tie that was withdrawn since is one of the changed ties.)
 */
bool NetworkVariable::affectedActors(int count,
	std::vector<char> * pAffected) const
{
	if (this->lallEffectsLocal < 0)
	{
		bool local = this->oneModeNetwork() && !this->symmetric() &&
			this->numberSettings() == 0 && this->lpermittedChangeFilters.empty();
		const Function * functions[3] = {this->pEvaluationFunction(),
			this->pEndowmentFunction(), this->pCreationFunction()};
		for (const Function * pFunction : functions)
		{
			for (const Effect * pEffect : pFunction->rEffects())
			{
				local = local && pEffect->pEffectInfo()->local();
			}
		}
		this->lallEffectsLocal = local;
	}
	std::vector<std::pair<int, int> > changes;
	if (!this->lallEffectsLocal ||
		!this->lpNetwork->changesSince(count, &changes))
	{
		return false;
	}
	for (const std::pair<int, int> & rChange : changes)
	{
		for (int actor : {rChange.first, rChange.second})
		{
			(*pAffected)[actor] = 1;
			for (IncidentTieIterator iter = this->lpNetwork->outTies(actor);
				iter.valid(); iter.next())
			{
				(*pAffected)[iter.actor()] = 1;
			}
			for (IncidentTieIterator iter = this->lpNetwork->inTies(actor);
				iter.valid(); iter.next())
			{
				(*pAffected)[iter.actor()] = 1;
			}
		}
	}
	return true;
}

namespace
{
// Effects of the objective function for which, after a change of the tie
// i -> j, the change statistics of an actor k that is not i or j and has no
// tie with these can be different only for the alters i and j
// (alterLocalEffects in initializeFRAN.r), and of these the effects that then
// are the same for all such k: they depend on the alter only.
const std::set<std::string> alterLocalEffects {"inInAss", "inOutAss",
	"outInAss", "outOutAss", "balance", "inStructEq", "nbrDist2", "sharedPop",
	"gwdspFF", "nbrDist2twice", "gwdspFB", "cycle4", "Jin", "Jout", "inPopX",
	"outPopX", "altDist2", "totDist2", "simDist2", "altInDist2", "totInDist2",
	"gwdspFFX", "gwdspFBX", "sameXInPop", "diffXInPop", "sameXCycle4",
	"sameInXCycle4"};
const std::set<std::string> alterOnlyEffects {"inPop", "inPopSqrt", "outPop",
	"outPopSqrt", "reciPop", "reciPopSqrt", "inPop.c", "outPop.c",
	"outPopMore", "outPopSqrtMore", "outPopThreshold", "antiIso", "antiInIso",
	"antiInIso2", "in2Plus", "in3Plus", "isolatePop"};
// For which actors k the change statistics can, after a change of the tie
// i -> j, be different only for the alters i and j and those that have a tie
// with i or j: 2 for all actors, 1 for all but i and j (effects that depend on
// degrees of the actor); effects that are not here, for no actor.
const std::map<std::string, int> nearAlterEffects {
	{"absDiffX", 2}, {"altDist2", 2}, {"altHigherEgoX", 2},
	{"altInDist2", 2}, {"altLThresholdX", 2}, {"altSqX", 2}, {"altX", 2},
	{"altX_nc", 2}, {"altXOutAct", 1}, {"antiInIso", 2}, {"antiInIso2", 2},
	{"antiIso", 2}, {"balance", 1}, {"between", 1}, {"cycle3", 2},
	{"cycle4", 1}, {"degAbsDiffX", 1}, {"degNegDiffX", 1},
	{"degPosDiffX", 1}, {"denseTriads", 2}, {"density", 2}, {"diffSqX", 2},
	{"diffX", 2}, {"diffXInPop", 2}, {"diffXOutAct", 1},
	{"diffXTransRecTrip", 2}, {"diffXTransTrip", 2}, {"divIn_ego", 1},
	{"divOut_ego", 1}, {"egoDiffX", 2}, {"egoLThresholdX", 2},
	{"egoPlusAltSqX", 2}, {"egoPlusAltX", 2}, {"egoSqX", 2}, {"egoX", 2},
	{"egoX_nc", 2}, {"egoXaltX", 2}, {"egoXaltXRecip", 2}, {"gwdspFB", 1},
	{"gwdspFBX", 1}, {"gwdspFF", 1}, {"gwdspFFX", 1}, {"gwespBB", 2},
	{"gwespBF", 2}, {"gwespFB", 2}, {"gwespFF", 2}, {"gwespRR", 2},
	{"higher", 2}, {"homXOutAct", 1}, {"homXTransTrip", 2}, {"in2Plus", 2},
	{"in3Plus", 2}, {"inAct", 1}, {"inAct.c", 1}, {"inAct2", 1},
	{"inAct_ego", 1}, {"inActSqrt", 1}, {"inActX", 1}, {"inInAss", 1},
	{"inIsDegree", 1}, {"inOutAss", 1}, {"inPop", 2}, {"inPop.c", 2},
	{"inPopSqrt", 2}, {"inPopX", 2}, {"inStructEq", 1}, {"isolateNet", 1},
	{"isolatePop", 2}, {"Jin", 1}, {"Jout", 1}, {"jumpXTransTrip", 2},
	{"nbrDist2", 1}, {"nbrDist2twice", 1}, {"outAct", 1}, {"outAct.c", 1},
	{"outAct2", 1}, {"outAct_ego", 1}, {"outActMore_ego", 1},
	{"outActSqrt", 1}, {"outActSqrtMore_ego", 1}, {"outActX", 1},
	{"outInv", 1}, {"outIso", 1}, {"outMore", 1}, {"outMore2", 1},
	{"outMore3", 1}, {"outMore_ego", 1}, {"outPop", 2}, {"outPop.c", 2},
	{"outPopMore", 2}, {"outPopSqrt", 2}, {"outPopSqrtMore", 2},
	{"outPopThreshold", 2}, {"outPopX", 2}, {"outSqInv", 1},
	{"outThreshold", 1}, {"outThreshold2", 1}, {"outTrunc", 1},
	{"outTrunc2", 1}, {"reciAct", 1}, {"reciAct2", 1}, {"reciAct_ego", 1},
	{"recip", 2}, {"reciPop", 2}, {"reciPopSqrt", 2}, {"sameInXCycle4", 1},
	{"sameX", 2}, {"sameXCycle4", 1}, {"sameXInPop", 2}, {"sameXOutAct", 1},
	{"sameXReciAct", 1}, {"sameXRecip", 2}, {"sameXTransRecTrip", 2},
	{"sameXTransTrip", 2}, {"sharedPop", 1}, {"simDist2", 1},
	{"simRecipX", 2}, {"simX", 2}, {"simXTransTrip", 2}, {"totDist2", 2},
	{"totInDist2", 2}, {"transMedTrip", 2}, {"transMedTripX", 2},
	{"transRecTrip", 2}, {"transRecTrip2", 2}, {"transTies", 1},
	{"transTrip", 2}, {"transTrip.EE", 2}, {"transTrip.FE", 2},
	{"transTrip.FR", 2}, {"transTrip1", 2}, {"transTrip2", 2},
	{"transTripX", 2}, {"unequalX", 2}, {"X", 2}, {"XRecip", 2}, {"XWX", 1}};

int nearAltersOfEffect(const EffectInfo * pInfo)
{
	const EffectInfo * parts[3] = {pInfo->pEffectInfo1(),
		pInfo->pEffectInfo2(), pInfo->pEffectInfo3()};
	if (parts[0])
	{
		// the product of the parts
		int result = 2;
		for (const EffectInfo * pPart : parts)
		{
			if (pPart)
			{
				result = min(result, nearAltersOfEffect(pPart));
			}
		}
		return result;
	}
#ifdef OBJECTIVE_TABLE_CHECK
	if (getenv("RSIENA_NEAR_CLASS") && pInfo->effectName() != "density" &&
		pInfo->effectName() != "recip")
	{
		return atoi(getenv("RSIENA_NEAR_CLASS"));
	}
#endif
	auto iter = nearAlterEffects.find(pInfo->effectName());
	return iter == nearAlterEffects.end() ? 0 : iter->second;
}

/**
 * The value of farChange of NetworkVariable::ObjectiveTable for this effect;
 * -1 if the effect can be different for all actors and alters. An interaction
 * effect is the product of its parts.
 */
int farChangeOfEffect(const EffectInfo * pInfo)
{
	const EffectInfo * parts[3] = {pInfo->pEffectInfo1(),
		pInfo->pEffectInfo2(), pInfo->pEffectInfo3()};
	if (parts[0])
	{
		int result = farChangeOfEffect(parts[0]);
		for (int k = 1; k < 3; k++)
		{
			if (parts[k])
			{
				const int part = farChangeOfEffect(parts[k]);
				result = result < 0 || part < 0 ? -1 :
					(result == part ? result : 1);
			}
		}
		return result;
	}
	const std::string & rName = pInfo->effectName();
	return pInfo->local() ? 0 : alterOnlyEffects.count(rName) ? 2 :
		alterLocalEffects.count(rName) ? 1 : -1;
}

// Above this value of an objective function change the terms are not kept
const double LARGE_LOGIT = 300;
// The sums are calculated anew after this number of updates
const int MAX_TABLE_UPDATES = 500;
}


/**
 * Determines whether the table for the objective-dependent rate can be used,
 * and prepares it.
 */
void NetworkVariable::setUpObjectiveTable()
{
	ObjectiveTable & T = this->lobjectiveTable;
	T.status = 0;
	const size_t n = this->n();
	if (!this->oneModeNetwork() || this->symmetric() ||
		this->numberSettings() > 0 || !this->lpermittedChangeFilters.empty())
	{
		return;
	}
	const Function * functions[3] = {this->pEvaluationFunction(),
		this->pEndowmentFunction(), this->pCreationFunction()};
	T.evaluationCount = functions[0]->rEffects().size();
	T.endowmentCount = functions[1]->rEffects().size();
	T.nearAlters = 2;
	for (const Function * pFunction : functions)
	{
		for (Effect * pEffect : pFunction->rEffects())
		{
			const int far = farChangeOfEffect(pEffect->pEffectInfo());
			if (far < 0)
			{
				return;
			}
			T.effects.push_back((NetworkEffect *) pEffect);
			T.farChange.push_back(far);
			T.near.push_back(nearAltersOfEffect(pEffect->pEffectInfo()));
			T.nearAlters = min(T.nearAlters, T.near.back());
			T.anyFar = T.anyFar || far > 0;
			T.anyFarPerActor = T.anyFarPerActor || far == 1;
		}
	}
	T.effectCount = T.effects.size();
	// at most 512 MB
	if (T.effectCount == 0 || n * n * (T.effectCount + 2) > (1u << 26))
	{
		return;
	}
	T.ties.assign(n * n, 0);
	T.terms.assign(n * n, 0);
	T.logits.assign(n * n, 0);
	T.contributions.assign(n * n * T.effectCount, 0);
	T.sums.assign(n, 0);
	T.values.assign(n, 0);
	T.gradientSums.assign(n * T.effectCount, 0);
	T.updates.assign(n, 0);
	T.large.assign(n, 0);
	T.different.assign(n, 0);
	T.isEndpoint.assign(n, 0);
	T.isNear.assign(n, 0);
	T.permitted.assign(n, 0);
	T.subset.resize(n);
	T.buffer.resize(n);
	for (int e = 0; e < T.effectCount; e++)
	{
		// not the endowment effects: these actors have no such ties
		if (T.farChange[e] && (e < T.evaluationCount ||
			e >= T.evaluationCount + T.endowmentCount))
		{
			T.farEffects.push_back(e);
		}
	}
	T.parameters.resize(T.effectCount);
	T.all.resize(n);
	for (size_t i = 0; i < n; i++)
	{
		T.all[i] = i;
	}
	T.status = 1;
}

/**
 * Adds factor times the term of this option to the sums of ego.
 */
inline void NetworkVariable::addObjectiveTerm(int ego, int alter,
	double factor)
{
	ObjectiveTable & T = this->lobjectiveTable;
	const size_t n = this->n();
	const int nE = T.effectCount;
	const double term = factor * T.terms[ego * n + alter];
	T.sums[ego] += term;
	if (term != 0 && T.gradientsValid)
	{
		const double * c = T.contributions.data() + (ego * n + alter) * nE;
		double * g = T.gradientSums.data() + ego * nE;
		for (int e = 0; e < nE; e++)
		{
			g[e] += term * c[e];
		}
		if (T.hessiansValid)
		{
			double * h = T.hessianSums.data() + (size_t) ego * nE * nE;
			for (int e1 = 0; e1 < nE; e1++)
			{
				const double product = term * c[e1];
				for (int e2 = 0; e2 <= e1; e2++)
				{
					h[e1 * nE + e2] += product * c[e2];
				}
			}
		}
	}
}

/**
 * Calculates the sums of ego from the terms.
 */
void NetworkVariable::sumObjectiveRow(int ego)
{
	ObjectiveTable & T = this->lobjectiveTable;
	const size_t n = this->n();
	const int nE = T.effectCount;
	T.updates[ego] = 0;
	T.sums[ego] = 0;
	if (!T.gradientsValid)
	{
		// four partial sums, which the processor can calculate in parallel
		const double * t = T.terms.data() + ego * n;
		double s[4] = {0, 0, 0, 0};
		size_t j = 0;
		for (; j + 4 <= n; j += 4)
		{
			s[0] += t[j];
			s[1] += t[j + 1];
			s[2] += t[j + 2];
			s[3] += t[j + 3];
		}
		for (; j < n; j++)
		{
			s[0] += t[j];
		}
		T.sums[ego] = (s[0] + s[1]) + (s[2] + s[3]);
		return;
	}
	std::fill_n(T.gradientSums.begin() + ego * nE, nE, 0.0);
	if (T.hessiansValid)
	{
		std::fill_n(T.hessianSums.begin() + (size_t) ego * nE * nE, nE * nE,
			0.0);
	}
	for (size_t j = 0; j < n; j++)
	{
		this->addObjectiveTerm(ego, j, 1);
	}
}

/**
 * Calculates the options of ego. near < 0: for all effects and alters.
 * Otherwise the alters that are not in T.nearActors are left out for the
 * effects e with T.near[e] >= near; this can be all effects, and then the
 * terms of these alters are not touched. The operations are those of
 * calculatePermissibleChanges and calculateTieFlipContributions.
 */
void NetworkVariable::updateObjectiveRow(int ego, int near)
{
	ObjectiveTable & T = this->lobjectiveTable;
	const size_t n = this->n();
	const int nE = T.effectCount;
	const bool whole = near < 0 || T.nearAlters < near;
	const std::vector<int> & rAlters = whole ? T.all : T.nearActors;
	const int count = rAlters.size();
	T.different[ego] = 1;
	this->pSimulation()->pCache()->initialize(ego);
	this->lego = ego;
	const double oldSum = T.sums[ego];
	double removed = 0;
	if (!whole)
	{
		for (int alter : rAlters)
		{
			removed += T.terms[ego * n + alter];
			this->addObjectiveTerm(ego, alter, -1);
		}
	}

	NetworkLongitudinalData * pData = (NetworkLongitudinalData *) this->pData();
	const bool withdrawalPermitted = !pData->upOnly(this->period());
	const bool creationPermitted = !pData->downOnly(this->period()) &&
		this->lpNetwork->outDegree(ego) < pData->maxDegree();
	const char * ties = T.ties.data() + ego * n;
	double * logits = T.logits.data() + ego * n;
	double * contributions = T.contributions.data() + ego * n * nE;
	for (int alter : rAlters)
	{
		T.permitted[alter] =
			ties[alter] ? withdrawalPermitted : creationPermitted;
	}
	for (IncidentTieIterator iter =
			pData->pStructuralTieNetwork(this->period())->outTies(ego);
		iter.valid(); iter.next())
	{
		T.permitted[iter.actor()] = 0;
	}
	T.permitted[ego] = 0; // no contributions; see below
	// first the effects with fewer alters (part 0), then the others
	for (int part = near < 0 ? 1 : 0; part < 2; part++)
	{
		const std::vector<int> & rPart = part ? T.all : T.nearActors;
		// per kind of effect: all alters, those with a tie, those without
		for (int kind = 0; kind < 3; kind++)
		{
			const int first = kind == 0 ? 0 : kind == 1 ? T.evaluationCount :
				T.evaluationCount + T.endowmentCount;
			const int last = kind == 0 ? T.evaluationCount : kind == 1 ?
				T.evaluationCount + T.endowmentCount : nE;
			int size = -1;
			for (int e = first; e < last; e++)
			{
				if (near >= 0 && (T.near[e] >= near) != (part == 0))
				{
					continue;
				}
				if (size < 0)
				{
					size = 0;
					for (int alter : rPart)
					{
						T.subset[size] = alter;
						size += T.permitted[alter] &&
							(kind == 0 || (ties[alter] != 0) == (kind == 1));
					}
				}
				if (size < (int) rPart.size())
				{
					for (int alter : rPart)
					{
						contributions[alter * nE + e] = 0;
					}
				}
				NetworkEffect * pEffect = T.effects[e];
				pEffect->preprocessEgo(ego);
				pEffect->calculateContributions(T.subset.data(), size,
					T.buffer.data());
				for (int k = 0; k < size; k++)
				{
					const int alter = T.subset[k];
					// tie withdrawals contribute in the opposite way
					contributions[alter * nE + e] =
						ties[alter] ? -T.buffer[k] : T.buffer[k];
				}
			}
		}
	}

	T.permitted[ego] = 1;
	const double * parameters = T.parameters.data();
	double maximum = 0;
	bool finite = true;
	for (int k = 0; k < count; k++)
	{
		const int alter = rAlters[k];
		double logit = R_NegInf;
		if (T.permitted[alter])
		{
			logit = 0;
			const double * c = contributions + alter * nE;
			for (int e = 0; e < nE; e++)
			{
				logit += parameters[e] * c[e];
			}
			maximum = max(maximum, logit);
			finite = finite && !std::isnan(logit);
		}
		logits[alter] = logit;
		T.buffer[k] = logit;
	}
	const char large = !finite || maximum > LARGE_LOGIT;
	T.largeCount += large - T.large[ego];
	T.large[ego] = large;
	if (large)
	{
		return;
	}
	fastExpShifted(T.buffer.data(), count, 0);
	double * terms = T.terms.data() + ego * n;
	for (int k = 0; k < count; k++)
	{
		terms[rAlters[k]] = T.buffer[k];
	}
	// If most of the sum was subtracted, the rest is less precise.
	if (whole || removed > 0.5 * oldSum ||
		++T.updates[ego] > MAX_TABLE_UPDATES)
	{
		this->sumObjectiveRow(ego);
	}
	else
	{
		for (int alter : rAlters)
		{
			this->addObjectiveTerm(ego, alter, 1);
		}
	}
}

/**
 * Finds the ties for which the table differs from the network, stores their
 * senders and receivers in T.endpoints, and updates T.ties. Returns false if
 * these are so many that a new table is better.
 */
bool NetworkVariable::changedObjectiveTies()
{
	ObjectiveTable & T = this->lobjectiveTable;
	const size_t n = this->n();
	T.endpoints.clear();
	auto addEndpoint = [&T](int actor)
	{
		if (!T.isEndpoint[actor])
		{
			T.isEndpoint[actor] = 1;
			T.endpoints.push_back(actor);
		}
	};
	std::vector<std::pair<int, int> > & changes = T.changes;
	changes.clear();
	if (this->lpNetwork->changesSince(T.modificationCount, &changes))
	{
		for (const std::pair<int, int> & rChange : changes)
		{
			char & rTie = T.ties[rChange.first * n + rChange.second];
			const char tie =
				this->lpNetwork->tieValue(rChange.first, rChange.second) != 0;
			// not if the change was undone
			if (tie != rTie)
			{
				rTie = tie;
				addEndpoint(rChange.first);
				addEndpoint(rChange.second);
			}
		}
	}
	else
	{
		for (size_t i = 0; i < n; i++)
		{
			char * ties = T.ties.data() + i * n;
			// mark the current ties with 2, then compare
			for (IncidentTieIterator iter = this->lpNetwork->outTies(i);
				iter.valid(); iter.next())
			{
				ties[iter.actor()] |= 2;
			}
			for (size_t j = 0; j < n; j++)
			{
				if (ties[j] == 1 || ties[j] == 2)
				{
					addEndpoint(i);
					addEndpoint(j);
				}
				ties[j] >>= 1;
			}
		}
	}
	return T.endpoints.size() <= n / 3 + 2;
}

/**
 * Updates the options of the actors that have no tie with the senders and
 * receivers of the changed ties: these actors as alters, for the effects that
 * depend on the alter.
 */
void NetworkVariable::updateFarObjectiveRows()
{
	ObjectiveTable & T = this->lobjectiveTable;
	const int n = this->n();
	const int nE = T.effectCount;
	const int size = T.endpoints.size();
	const int nF = T.farEffects.size();
	const double * parameters = T.parameters.data();
	// per endpoint and effect of T.farEffects
	std::vector<double> & now = T.farNow;
	std::vector<double> & difference = T.farDifference;
	std::vector<double> & factor = T.farFactor;
	now.resize(size * nF);
	difference.resize(size);
	factor.resize(size);
	bool first = true;
	for (int ego = 0; ego < n; ego++)
	{
		if (T.isNear[ego] || T.large[ego])
		{
			continue;
		}
		T.different[ego] = 1;
		double * contributions =
			T.contributions.data() + (size_t) ego * n * nE;
		double * logits = T.logits.data() + (size_t) ego * n;
		double * terms = T.terms.data() + (size_t) ego * n;
		if (first || T.anyFarPerActor)
		{
			this->pSimulation()->pCache()->initialize(ego);
			this->lego = ego;
			for (int f = 0; f < nF; f++)
			{
				const int e = T.farEffects[f];
				if (first || T.farChange[e] == 1)
				{
					T.effects[e]->preprocessEgo(ego);
					T.effects[e]->calculateContributions(T.endpoints.data(),
						size, T.buffer.data());
					for (int k = 0; k < size; k++)
					{
						now[k * nF + f] = T.buffer[k];
					}
				}
			}
			for (int k = 0; k < size; k++)
			{
				// there is no tie from ego to this alter; if a tie is not
				// permitted, the contributions are 0 and not used
				double sum = 0;
				for (int f = 0; f < nF; f++)
				{
					const int e = T.farEffects[f];
					sum += parameters[e] * (now[k * nF + f] -
						contributions[T.endpoints[k] * nE + e]);
				}
				difference[k] = sum;
				factor[k] = fastExp(sum);
			}
			// the values for other actors are equal if this actor was
			// permitted to have these ties
			first = false;
			for (int k = 0; k < size; k++)
			{
				first = first || logits[T.endpoints[k]] == R_NegInf;
			}
		}
		bool again = ++T.updates[ego] > MAX_TABLE_UPDATES;
		for (int k = 0; k < size; k++)
		{
			const int alter = T.endpoints[k];
			if (logits[alter] == R_NegInf)
			{
				continue; // not permitted
			}
			double * c = contributions + alter * nE;
			logits[alter] += difference[k];
			if (!(logits[alter] <= LARGE_LOGIT))
			{
				T.large[ego] = 1;
				T.largeCount++;
				break;
			}
			const double oldTerm = terms[alter];
			again = again || oldTerm > 0.5 * T.sums[ego];
			if (T.gradientsValid && !again)
			{
				this->addObjectiveTerm(ego, alter, -1);
			}
			for (int f = 0; f < nF; f++)
			{
				c[T.farEffects[f]] = now[k * nF + f];
			}
			// a very small term has lost its precision
			const double newTerm = oldTerm > 1e-200 ? oldTerm * factor[k] :
				fastExp(logits[alter]);
			terms[alter] = newTerm;
			if (T.gradientsValid && !again)
			{
				this->addObjectiveTerm(ego, alter, 1);
			}
			else
			{
				T.sums[ego] += newTerm - oldTerm;
			}
		}
		if (again && !T.large[ego])
		{
			if (T.updates[ego] > MAX_TABLE_UPDATES)
			{
				// also the terms, which have accumulated differences
				for (int alter = 0; alter < n; alter++)
				{
					if (logits[alter] != R_NegInf)
					{
						double logit = 0;
						for (int e = 0; e < nE; e++)
						{
							logit += parameters[e] *
								contributions[alter * nE + e];
						}
						logits[alter] = logit;
						terms[alter] = fastExp(logit);
					}
				}
			}
			this->sumObjectiveRow(ego);
		}
	}
}

/**
 * See DependentVariable::updateObjectiveTable. After a change of ties, only
 * the options are calculated that can be different: for the senders and
 * receivers of the changed ties and the actors with a tie to or from these,
 * the options for the senders and receivers and the actors with a
 * tie to or from these (see nearAlterEffects); and for all
 * others, the senders and receivers as alters, if there are effects that
 * depend on the alter.
 */
bool NetworkVariable::updateObjectiveTable(bool othersChanged,
	double * values, double * gradients, double * hessians)
{
	ObjectiveTable & T = this->lobjectiveTable;
	if (T.status < 0)
	{
		this->setUpObjectiveTable();
	}
	if (T.status == 0)
	{
		return false;
	}
	if (this->remembersObjectiveRateValues() && !T.anyFar && !gradients)
	{
		// In maximum likelihood most states occur again. If only the ties near
		// an actor matter, most values then are remembered, which is faster.
		T.valid = T.valid && !othersChanged;
		return false;
	}
	const int n = this->n();
	const size_t nE = T.effectCount;
	bool whole = othersChanged || !T.valid;
	const bool allSums = (gradients && !T.gradientsValid) ||
		(hessians && !T.hessiansValid);
	T.gradientsValid = gradients != 0;
	T.hessiansValid = hessians != 0;
	if (hessians && T.hessianSums.empty())
	{
		T.hessianSums.assign(n * nE * nE, 0);
	}
	T.valid = false; // until this is finished
	if (whole)
	{
		std::fill(T.isEndpoint.begin(), T.isEndpoint.end(), 0);
		std::fill(T.isNear.begin(), T.isNear.end(), 0);
		std::fill(T.ties.begin(), T.ties.end(), 0);
		for (TieIterator iter = this->lpNetwork->ties(); iter.valid();
			iter.next())
		{
			T.ties[(size_t) iter.ego() * n + iter.alter()] = 1;
		}
		T.endpoints.clear();
	}
	else
	{
		whole = !this->changedObjectiveTies();
	}
	for (int actor : T.endpoints)
	{
		T.isEndpoint[actor] = 0;
	}
	T.modificationCount = this->lpNetwork->modificationCount();

	this->getStepType();
	if (whole)
	{
		for (size_t e = 0; e < nE; e++)
		{
			T.parameters[e] = T.effects[e]->parameter();
		}
		for (int i = 0; i < n; i++)
		{
			this->updateObjectiveRow(i, -1);
		}
	}
	else
	{
		T.nearActors.clear();
		auto addNear = [&T](int actor)
		{
			if (!T.isNear[actor])
			{
				T.isNear[actor] = 1;
				T.nearActors.push_back(actor);
			}
		};
		for (int actor : T.endpoints)
		{
			addNear(actor);
		}
		const size_t endpointCount = T.nearActors.size();
		// a maximum degree can change which options are permitted
		const bool maximumDegree =
			((NetworkLongitudinalData *) this->pData())->maxDegree() < n;
		for (int actor : T.endpoints)
		{
			for (IncidentTieIterator iter = this->lpNetwork->outTies(actor);
				iter.valid(); iter.next())
			{
				addNear(iter.actor());
			}
			for (IncidentTieIterator iter = this->lpNetwork->inTies(actor);
				iter.valid(); iter.next())
			{
				addNear(iter.actor());
			}
		}
		if (allSums)
		{
			for (int i = 0; i < n; i++)
			{
				T.different[i] = 1;
				if (!T.large[i])
				{
					this->sumObjectiveRow(i);
				}
			}
		}
		for (size_t k = 0; k < T.nearActors.size(); k++)
		{
			const int actor = T.nearActors[k];
			const bool endpoint = k < endpointCount;
			this->updateObjectiveRow(actor, T.large[actor] ||
				(endpoint && maximumDegree) ? -1 : endpoint ? 2 : 1);
		}
		if (T.largeCount > 0)
		{
			for (int i = 0; i < n; i++)
			{
				if (T.large[i] && !T.isNear[i])
				{
					this->updateObjectiveRow(i, -1);
				}
			}
		}
		if (T.anyFar && !T.endpoints.empty())
		{
			this->updateFarObjectiveRows();
		}
		for (int actor : T.nearActors)
		{
			T.isNear[actor] = 0;
		}
	}

	const double logCount = log((double) n);
	for (int i = 0; i < n; i++)
	{
		if (T.different[i])
		{
			double * gradient = gradients ? gradients + i * nE : 0;
			double * hessian = hessians ? hessians + i * nE * nE : 0;
			if (T.large[i])
			{
				T.values[i] = this->logMeanExpObjective(i, gradient, hessian);
			}
			else
			{
				const double sum = T.sums[i];
				T.values[i] = fastLog(sum) - logCount;
				if (gradient)
				{
					for (size_t e = 0; e < nE; e++)
					{
						gradient[e] = T.gradientSums[i * nE + e] / sum;
					}
				}
				if (hessian)
				{
					const double * h = T.hessianSums.data() + i * nE * nE;
					for (size_t e1 = 0; e1 < nE; e1++)
					{
						for (size_t e2 = 0; e2 <= e1; e2++)
						{
							hessian[e1 * nE + e2] = hessian[e2 * nE + e1] =
								h[e1 * nE + e2] / sum -
								gradient[e1] * gradient[e2];
						}
					}
				}
			}
			T.different[i] = 0;
		}
		values[i] = T.values[i];
	}
	T.valid = true;
#ifdef OBJECTIVE_TABLE_CHECK
	{
		// the largest differences, in the environment variable RSIENA_CHECK
		struct { double v = 0, g = 0, h = 0; double count = 0; } check;
		if (getenv("RSIENA_CHECK"))
			sscanf(getenv("RSIENA_CHECK"), "%lf %lf %lf %lf", &check.v,
				&check.g, &check.h, &check.count);
		std::vector<double> g(nE), h(nE * nE);
		for (int i = 0; i < n; i++)
		{
			const double v = this->logMeanExpObjective(i,
				gradients ? g.data() : 0, hessians ? h.data() : 0);
			check.count++;
			check.v = max(check.v, fabs(v - values[i]));
			for (size_t e = 0; gradients && e < nE; e++)
				check.g = max(check.g, fabs(g[e] - gradients[i * nE + e]));
			for (size_t e = 0; hessians && e < nE * nE; e++)
				check.h = max(check.h, fabs(h[e] - hessians[i * nE * nE + e]));
		}
		char text[200];
		snprintf(text, 200, "%g %g %g %g", check.v, check.g, check.h,
			check.count);
		setenv("RSIENA_CHECK", text, 1);
	}
#endif
	return true;
}

/**
 * localML with alter-local effects (MLSimulation::
 * alterLocalChoiceProbability): the logits of the tie flips of ego to the
 * count given alters in the current state, -inf for those not permitted.
 * The operations are those of calculateTieFlipContributions and
 * calculateTieFlipProbabilities (without settings, so no universal offset),
 * in the same order, so the values are the same. Returns false, computing
 * nothing, if this is not possible.
 */
bool NetworkVariable::tieFlipLogits(int ego, const int * alters, int count,
	double * logits)
{
	if (this->numberSettings() > 0 || this->symmetric() ||
		!this->oneModeNetwork() ||
		this->pSimulation()->pModel()->needChangeContributions())
	{
		return false;
	}
	this->pSimulation()->pCache()->initialize(ego);
	this->lego = ego;
	this->getStepType();
	this->preprocessEgo(ego);
	// Whether the alters are permitted, as calculatePermissibleChanges finds
	// it for all alters; with filters (other networks) that is called.
	NetworkLongitudinalData * pData = (NetworkLongitudinalData *) this->pData();
	const bool filters = !this->lpermittedChangeFilters.empty();
	if (filters)
	{
		this->calculatePermissibleChanges();
	}
	const bool withdrawalPermitted = !pData->upOnly(this->period());
	const bool creationPermitted = (!pData->downOnly(this->period())) &&
		this->lpNetwork->outDegree(ego) < pData->maxDegree();
	const Network * pStructural =
		pData->pStructuralTieNetwork(this->period());

	const vector<Effect *> & rEvaluationEffects =
		this->pEvaluationFunction()->rEffects();
	const vector<Effect *> & rEndowmentEffects =
		this->pEndowmentFunction()->rEffects();
	const vector<Effect *> & rCreationEffects =
		this->pCreationFunction()->rEffects();
	for (int k = 0; k < count; k++)
	{
		const int alter = alters[k];
		const bool outTie = this->lpNetworkCache->outTieExists(alter);
		const bool notEgo = alter != ego;
		bool permitted = true; // no change is always permitted
		if (filters)
		{
			permitted = this->lpermitted[alter];
		}
		else if (notEgo)
		{
			permitted = (outTie ? withdrawalPermitted : creationPermitted) &&
				!pStructural->tieValue(ego, alter);
		}
		if (!permitted)
		{
			logits[k] = R_NegInf;
			continue;
		}
		double logit = 0;
		double c = 0;
		if (notEgo)
		{
			// tie withdrawals contribute in the opposite way
			const double sign = outTie ? -1.0 : 1.0;
			for (unsigned i = 0; i < rEvaluationEffects.size(); i++)
			{
				NetworkEffect * pEffect = (NetworkEffect *) rEvaluationEffects[i];
				pEffect->calculateContributions(&alter, 1, &c);
				logit += pEffect->parameter() * (sign * c);
			}
		}
		if (outTie)
		{
			for (unsigned i = 0; i < rEndowmentEffects.size(); i++)
			{
				NetworkEffect * pEffect = (NetworkEffect *) rEndowmentEffects[i];
				pEffect->calculateContributions(&alter, 1, &c);
				logit += pEffect->parameter() * (-c);
			}
		}
		else if (notEgo)
		{
			for (unsigned i = 0; i < rCreationEffects.size(); i++)
			{
				NetworkEffect * pEffect = (NetworkEffect *) rCreationEffects[i];
				pEffect->calculateContributions(&alter, 1, &c);
				logit += pEffect->parameter() * c;
			}
		}
		logits[k] = logit;
	}
	return true;
}

/**
 * Updates the derivatives for effects
 * according to the current miniStep in the chain.
 */
void NetworkVariable::accumulateDerivatives() const
{
	int totalEvaluationEffects = this->pEvaluationFunction()->rEffects().size();
	int totalEndowmentEffects = this->pEndowmentFunction()->rEffects().size();
	int totalCreationEffects = this->pCreationFunction()->rEffects().size();
	int totalEffects =
		totalEvaluationEffects + totalEndowmentEffects + totalCreationEffects;
	Effect * pEffect1;
	Effect * pEffect2;
	double derivative;
	double * product = new double[totalEffects];
	double contribution1 = 0.0;
	double contribution2 = 0.0;

//	Rprintf("%d %d %d\n",totalEvaluationEffects,totalEndowmentEffects,
//		totalEffects);
	for (int effect1 = 0; effect1 < totalEffects; effect1++)
	{
		product[effect1] = 0.0;
		int endowment1 = effect1 - totalEvaluationEffects;
		int creation1 = effect1 - totalEvaluationEffects - totalEndowmentEffects;

		if (effect1 < totalEvaluationEffects)
		{
			pEffect1 = this->pEvaluationFunction()->rEffects()[effect1];
		}
		else if (effect1 < totalEvaluationEffects + totalEndowmentEffects)
		{
			pEffect1 = this->pEndowmentFunction()->rEffects()[endowment1];
		}
		else
		{
			pEffect1 = this->pCreationFunction()->rEffects()[creation1];
		}

		for (int alter = 0; alter < this->m(); alter++)
		{
			//	Rprintf("accum %d %d %d\n", alter, this->lpermitted[alter], this->lego);
			if (this->lpermitted[alter])
			{
				if (effect1 < totalEvaluationEffects)
				{
					product[effect1] +=
						this->levaluationEffectContribution[effect1][alter] *
						this->lprobabilities[alter];
				}
				else if (effect1 < totalEvaluationEffects + totalEndowmentEffects)
				{
					product[effect1] +=
						this->lendowmentEffectContribution[endowment1][alter] *
						this->lprobabilities[alter];
				}
				else
				{
					product[effect1] +=
						this->lcreationEffectContribution[creation1][alter] *
						this->lprobabilities[alter];
				}

				//	Rprintf("%d %d %f\n", alter, effect1, product[effect1]);
			}
		}
		for (int effect2 = effect1; effect2 < totalEffects; effect2++)
		{
			int endowment2 = effect2 - totalEvaluationEffects;
			int creation2 = effect2 - totalEvaluationEffects -
				totalEndowmentEffects;
			derivative = 0.0;

			if (effect2 < totalEvaluationEffects)
			{
				pEffect2 = this->pEvaluationFunction()->rEffects()[effect2];
			}
			else if (effect2 < totalEvaluationEffects + totalEndowmentEffects)
			{
				pEffect2 =
					this->pEndowmentFunction()->rEffects()[endowment2];
			}
			else
			{
				pEffect2 = this->pCreationFunction()->rEffects()[creation2];
			}

			for (int alter = 0; alter < this->m(); alter++)
			{
				if (this->lpermitted[alter])
				{
					if (effect1 < totalEvaluationEffects)
					{
						contribution1 =
							this->levaluationEffectContribution[effect1][alter];
					}
					else if (effect1 <
						totalEvaluationEffects + totalEndowmentEffects)
					{
						contribution1 =
							this->lendowmentEffectContribution[endowment1][alter];
					}
					else
					{
						contribution1 =
							this->lcreationEffectContribution[creation1][alter];
					}

					if (effect2 < totalEvaluationEffects)
					{
						contribution2 =
							this->levaluationEffectContribution[effect2][alter];
					}
					else if (effect2 <
						totalEvaluationEffects + totalEndowmentEffects)
					{
						contribution2 =
							this->lendowmentEffectContribution[endowment2][alter];
					}
					else
					{
						contribution2 =
							this->lcreationEffectContribution[creation2][alter];
					}


					derivative -=
						contribution1 * contribution2 *
						this->lprobabilities[alter];
					// Rprintf("deriv 2 %d %d %d %d %d %f %f %f %f %x %x\n",
					//alter,
					// 	effect1,
					// 	effect2, relativeEffect1, relativeEffect2,
					// 	derivative, contribution1, contribution2,
					// 	//	this->levaluationEffectContribution[effect1][alter],
					// 	//this->levaluationEffectContribution[effect2][alter],
					// 	this->lprobabilities[alter], pEffect1, pEffect2);
				}
			}

			this->pSimulation()->addDerivative(pEffect1->pEffectInfo(),
				pEffect2->pEffectInfo(), derivative);
		}
	}

	for (int effect1 = 0; effect1 < totalEffects; effect1++)
	{
		int endowment1 = effect1 - totalEvaluationEffects;
		int creation1 = effect1 - totalEvaluationEffects - totalEndowmentEffects;

		for (int effect2 = effect1; effect2 < totalEffects; effect2++)
		{
			int endowment2 = effect2 - totalEvaluationEffects;
			int creation2 = effect2 - totalEvaluationEffects -
				totalEndowmentEffects;
			if (effect1 < totalEvaluationEffects)
			{
				pEffect1 = this->pEvaluationFunction()->rEffects()[effect1];
			}
			else if (effect1 < totalEvaluationEffects + totalEndowmentEffects)
			{
				pEffect1 = this->pEndowmentFunction()->rEffects()[endowment1];
			}
			else
			{
				pEffect1 = this->pCreationFunction()->rEffects()[creation1];
			}

			if (effect2 < totalEvaluationEffects)
			{
				pEffect2 = this->pEvaluationFunction()->rEffects()[effect2];
			}
			else if (effect2 < totalEvaluationEffects + totalEndowmentEffects)
			{
				pEffect2 = this->pEndowmentFunction()->rEffects()[endowment2];
			}
			else
			{
				pEffect2 = this->pCreationFunction()->rEffects()[creation2];
			}

			this->pSimulation()->addDerivative(pEffect1->pEffectInfo(),
				pEffect2->pEffectInfo(), product[effect1] * product[effect2]);
		}
	}

	delete [] product;
}

//	Rprintf("deriv %f\n", derivative;



/**
 * Returns whether applying the given ministep on the current state of this
 * variable would be valid with respect to all constraints. One can disable
 * the checking of up-only and down-only conditions.
 */
bool NetworkVariable::validMiniStep(const MiniStep * pMiniStep,
	bool checkUpOnlyDownOnlyConditions) const
{
	bool valid = DependentVariable::validMiniStep(pMiniStep);

	if (valid && !pMiniStep->diagonal())
	{
		NetworkLongitudinalData * pData =
			(NetworkLongitudinalData *) this->pData();
		const NetworkChange * pNetworkChange =
			static_cast<const NetworkChange *>(pMiniStep);
		int i = pNetworkChange->ego();
		int j = pNetworkChange->alter();

		if (this->lpNetwork->tieValue(i, j))
		{
			if (checkUpOnlyDownOnlyConditions)
			{
				valid = !pData->upOnly(this->period());
			}
		}
		else
		{
			if (checkUpOnlyDownOnlyConditions)
			{
				valid = !pData->downOnly(this->period());
			}

			valid &= this->lpNetwork->outDegree(i) < pData->maxDegree() &&
				this->pReceivers()->active(j);
		}

		if (valid)
		{
			valid = !pData->structural(i, j, this->period());
		}

		// The filters may add some more conditions.

		for (unsigned f = 0;
			f < this->lpermittedChangeFilters.size() && valid;
			f++)
		{
			PermittedChangeFilter * pFilter = this->lpermittedChangeFilters[f];
			valid = pFilter->validMiniStep(pNetworkChange);
		}
	}

	return valid;
}


/**
 * Generates a random ministep for the given ego.
 */
MiniStep * NetworkVariable::randomMiniStep(int ego)
{
	this->pSimulation()->pCache()->initialize(ego);
	this->lego = ego;
	this->calculateTieFlipProbabilities();

	int m = 0;
	if (this->oneModeNetwork())
	{
		m = this->m();
	}
	else
	{
		m = this->m() + 1;
	}
	int alter = nextIntWithProbabilities(m, this->lprobabilities);

	MiniStep * pMiniStep =
		new NetworkChange(this->lpData, ego, alter,
			this->diagonalMiniStep(ego, alter));
	pMiniStep->logChoiceProbability(log(this->lprobabilities[alter]));

	return pMiniStep;
}


/**
 * Returns if the observed value for the option of the given ministep
 * is missing at either end of the period.
 */
bool NetworkVariable::missing(const MiniStep * pMiniStep) const
{
	const NetworkChange * pNetworkChange =
		static_cast<const NetworkChange *>(pMiniStep);

	return this->lpData->missing(pNetworkChange->ego(),
		pNetworkChange->alter(),
		this->period()) ||
		this->lpData->missing(pNetworkChange->ego(),
			pNetworkChange->alter(),
			this->period() + 1);
}

/**
 * Returns if the given ministep is structurally determined in the period.
 */
bool NetworkVariable::structural(const MiniStep * pMiniStep) const
{
	const NetworkChange * pNetworkChange =
		static_cast<const NetworkChange *>(pMiniStep);
	return !pMiniStep->diagonal() &&
		this->lpData->structural(pNetworkChange->ego(),
			pNetworkChange->alter(),
			this->period());
}


// ----------------------------------------------------------------------------
// Section: Properties
// ----------------------------------------------------------------------------

/**
 * Returns if this is a network variable.
 */
bool NetworkVariable::networkVariable() const
{
	return true;
}

/**
 * Returns if this is a symmetric network variable.
 */
bool NetworkVariable::symmetric() const
{
	const OneModeNetworkLongitudinalData * pData =
		dynamic_cast<const OneModeNetworkLongitudinalData *>(this->lpData);
	if (pData)
	{
		return pData->symmetric();
	}
	else
	{
		return false;
	}
}

/**
 * Returns if there are any constraints on the permitted changes of this
 * variable.
 */
bool NetworkVariable::constrained() const
{
	return DependentVariable::constrained() ||
		!this->lpermittedChangeFilters.empty();
}

/**
 * Returns the value of the alter in the current step. Only used for model type
 * B with symmetric networks; and for model type DOUBLESTEP
 */
int NetworkVariable::alter() const
{
//	Rprintf("in net %d\n", this->lalter);
	return this->lalter;
}

/**
 * Returns whether this is a diagonal step, for non-symmetric cases only
 */
bool NetworkVariable::diagonalMiniStep(int ego, int alter) const
{
	return (!this->oneModeNetwork() && alter == this->m()) ||
		(this->oneModeNetwork() && ego == alter);
}

void NetworkVariable::initializeSetting() {
	NetworkLongitudinalData * pNetworkData =
		dynamic_cast<NetworkLongitudinalData *>(this->pData());
	Setting* setting = lsettings[stepType()];
	string covariateName = pNetworkData->rSettingNames().at(this->stepType()).getCovarName();
	if (pSimulation()->pData()->pConstantDyadicCovariate(covariateName)) {
		setting->initDyadicSetting(
				pSimulation()->pData()->pConstantDyadicCovariate(covariateName)->rRowValues(
					ego()), ego());
	}
	if (pSimulation()->pData()->pChangingDyadicCovariate(covariateName)) {
		setting->initDyadicSetting(
				pSimulation()->pData()->pChangingDyadicCovariate(covariateName)->rRowValues(
					ego(), period()), ego());
	}
	setting->initSetting(ego());
}

const Setting * NetworkVariable::setting(int i) const {
	if (i >= numberSettings()) return 0;
	return lsettings[i];
}

}
