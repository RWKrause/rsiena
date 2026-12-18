/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: SquaredDegreeEffect.cpp
 *
 * Description: This file contains the implementation of the
 * SquaredDegreeEffect class.
 *****************************************************************************/

#include <stdexcept>
#include "SquaredDegreeEffect.h"
#include "network/Network.h"
#include "network/OneModeNetwork.h"
#include "data/NetworkLongitudinalData.h"
#include "model/EffectInfo.h"
#include "data/Data.h"

using namespace std;

namespace siena
{

/**
 * Constructor.
 */
SquaredDegreeEffect::SquaredDegreeEffect(const EffectInfo * pEffectInfo,
	DegreeType type) : NetworkEffect(pEffectInfo)
{
	this->ltype = type;
	this->lvariableName = pEffectInfo->variableName();
}


/**
 * Initializes this effect; the centering constant is the average degree
 * over all observations.
 */
void SquaredDegreeEffect::initialize(const Data * pData, State * pState,
	int period, Cache * pCache)
{
	NetworkEffect::initialize(pData, pState, period, pCache);
	NetworkLongitudinalData * pNetworkData =
		pData->pNetworkData(this->lvariableName);
	switch (this->ltype)
	{
	case OUT_ACT:
	case OUT_POP:
		this->lcentering = pNetworkData->averageOutDegree();
		break;
	case IN_ACT:
	case IN_POP:
		this->lcentering = pNetworkData->averageInDegree();
		break;
	case RECI_ACT:
	case RECI_POP:
		this->lcentering = pNetworkData->averageReciprocalDegree();
		break;
	}
}


/**
 * Returns (degree - centering)^2.
 */
double SquaredDegreeEffect::squaredCentered(double degree) const
{
	double centered = degree - this->lcentering;
	return centered * centered;
}


/**
 * Returns the reciprocated degree of the given actor.
 */
int SquaredDegreeEffect::reciprocalDegree(int actor) const
{
	const OneModeNetwork * pONetwork =
		dynamic_cast<const OneModeNetwork *>(this->pNetwork());
	if (!pONetwork)
	{
		throw runtime_error(
			"One-mode network expected in " +
			this->pEffectInfo()->effectName());
	}
	return pONetwork->reciprocalDegree(actor);
}


/**
 * Calculates the contribution of a tie flip to the given actor:
 * the statistic of ego with the tie to alter minus the statistic
 * without this tie.
 */
double SquaredDegreeEffect::calculateContribution(int alter) const
{
	const Network * pNetwork = this->pNetwork();
	int ego = this->ego();
	bool outTie = this->outTieExists(alter);
	double change = 0;

	switch (this->ltype)
	{
	case OUT_ACT:
	{
		// s_i = d (d - c)^2, with d the out-degree of ego
		int d = pNetwork->outDegree(ego) - (outTie ? 1 : 0);
		change = (d + 1) * this->squaredCentered(d + 1) -
			d * this->squaredCentered(d);
		break;
	}
	case IN_ACT:
		change = this->squaredCentered(pNetwork->inDegree(ego));
		break;
	case IN_POP:
		// the in-degree of alter with the tie
		change = this->squaredCentered(
			pNetwork->inDegree(alter) + (outTie ? 0 : 1));
		break;
	case OUT_POP:
		change = this->squaredCentered(pNetwork->outDegree(alter));
		break;
	case RECI_ACT:
	{
		// s_i = d (r - c)^2, with d the out-degree and r the reciprocated
		// degree of ego; both without the tie to alter
		bool inTie = this->inTieExists(alter);
		int d = pNetwork->outDegree(ego) - (outTie ? 1 : 0);
		int r = this->reciprocalDegree(ego) - ((outTie && inTie) ? 1 : 0);
		int rWithTie = r + (inTie ? 1 : 0);
		change = (d + 1) * this->squaredCentered(rWithTie) -
			d * this->squaredCentered(r);
		break;
	}
	case RECI_POP:
	{
		// the reciprocated degree of alter with the tie
		int r = this->reciprocalDegree(alter);
		if (this->inTieExists(alter) && !outTie)
		{
			r++;
		}
		change = this->squaredCentered(r);
		break;
	}
	}
	return change;
}


/**
 * The contribution of the tie from the implicit ego to the given alter
 * to the statistic. It is assumed that preprocessEgo(ego) has been
 * called before. For the endowment and creation statistics, this is
 * evaluated in the start network (endowment) or the current network
 * (creation), summed over the lost or gained ties.
 */
double SquaredDegreeEffect::tieStatistic(int alter)
{
	const Network * pNetwork = this->pNetwork();
	int ego = this->ego();
	double statistic = 0;

	switch (this->ltype)
	{
	case OUT_ACT:
		statistic = this->squaredCentered(pNetwork->outDegree(ego));
		break;
	case IN_ACT:
		statistic = this->squaredCentered(pNetwork->inDegree(ego));
		break;
	case IN_POP:
		statistic = this->squaredCentered(pNetwork->inDegree(alter));
		break;
	case OUT_POP:
		statistic = this->squaredCentered(pNetwork->outDegree(alter));
		break;
	case RECI_ACT:
		statistic = this->squaredCentered(this->reciprocalDegree(ego));
		break;
	case RECI_POP:
		statistic = this->squaredCentered(this->reciprocalDegree(alter));
		break;
	}
	return statistic;
}


SIENA_NETWORK_BATCH_CONTRIBUTIONS(SquaredDegreeEffect)

}
