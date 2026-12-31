/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: DependentVariable.h
 *
 * Description: This file contains the definition of the
 * DependentVariable class.
 *****************************************************************************/

#ifndef DEPENDENTVARIABLE_H_
#define DEPENDENTVARIABLE_H_

#include <map>
#include <vector>
#include <string>
#include "utils/NamedObject.h"
#include "model/Function.h"

namespace siena
{

// ----------------------------------------------------------------------------
// Section: Enumerations
// ----------------------------------------------------------------------------

/**
 * This enumeration defines the possible types of model for symmetric,
 * undirected networks;
 * and the possible types of model for behavioral variables.
 */
	enum NetworkModelType { NOTUSED, NORMAL, AFORCE, AAGREE, BFORCE, BAGREE, BJOINT,
		DOUBLESTEP25, DOUBLESTEP50, DOUBLESTEP75, DOUBLESTEP100, NETCONTEMP };
	enum BehaviorModelType { OUTOFUSE, RESTRICT, ABSORB };

// ----------------------------------------------------------------------------
// Section: Forward declarations
// ----------------------------------------------------------------------------

class ConstantCovariate;
class ChangingCovariate;
class NetworkVariable;
class BehaviorVariable;
class EffectValueTable;
class EpochSimulation;
class ActorSet;
class SimulationActorSet;
class LongitudinalData;
class BehaviorLongitudinalData;
class NetworkLongitudinalData;
class Network;
class EffectInfo;
class StructuralRateEffect;
class DiffusionRateEffect; // necessary to forward declare?
class MiniStep;
class DependentVariable;

/**
 * One change of a dependent variable made by an ML ministep, recorded so that
 * it can be undone (see MLSimulation::setStateBefore): the tie ego -> alter
 * (alter >= 0) or the behavior of ego (alter == -1) had the value oldValue.
 */
struct MLUndoRecord
{
	DependentVariable * pVariable;
	int ego;
	int alter;
	int oldValue;
};
class Setting;


// ----------------------------------------------------------------------------
// Section: DependentVariable class
// ----------------------------------------------------------------------------

/**
 * This class represents a certain dependent variable. It is the base class of
 * NetworkVariable and BehaviorVariable.
 * The class stores the current state of the variable and provides methods
 * supporting simulations of actor-based models.
 */
class DependentVariable : public NamedObject
{
public:
	DependentVariable(std::string name,
		const ActorSet * pActorSet,
		EpochSimulation * pSimulation);
	virtual ~DependentVariable();

	void initializeRateFunction();
	void initializeEvaluationFunction();
	void initializeEndowmentFunction();
	void initializeCreationFunction();

	inline const SimulationActorSet * pActorSet() const;
	int n() const;
	virtual int m() const = 0;
	virtual LongitudinalData * pData() const = 0;
	int id() const;
	virtual bool networkVariable() const;

	// The log of ML ministep changes (0: changes are not recorded)
	std::vector<MLUndoRecord> * pUndoLog() const { return this->lpUndoLog; }
	void pUndoLog(std::vector<MLUndoRecord> * pLog) { this->lpUndoLog = pLog; }
	virtual bool behaviorVariable() const;
	virtual bool symmetric() const;
	virtual bool constrained() const;
	virtual NetworkModelType networkModelType() const;
	virtual BehaviorModelType behaviorModelType() const;
	virtual int modificationCount() const = 0;
	virtual bool networkModelTypeB() const;
	virtual bool networkModelTypeDoubleStep() const;
	virtual double networkDoubleStepProb() const;
	virtual int alter() const;

	inline const Function * pEvaluationFunction() const;
	inline const Function * pEndowmentFunction() const;
	inline const Function * pCreationFunction() const;

	virtual void initialize(int period);
	inline int period() const;
	virtual bool canMakeChange(int actor) const;
	virtual void makeChange(int actor) = 0;
	bool successfulChange() const;

	virtual void actOnJoiner(const SimulationActorSet * pActorSet,
		int actor);
	virtual void actOnLeaver(const SimulationActorSet * pActorSet,
		int actor);
	virtual void setLeaverBack(const SimulationActorSet * pActorSet,
		int actor) = 0;

	void calculateRates();
	double totalRate() const;
	double nonSettingsRate() const;
	double rate(int actor) const;
	// the rates of all actors (rate(i) = rates()[i]), for loops over actors
	const double * rates() const { return this->lrate; }
	inline double basicRate() const;

	int simulatedDistance() const;

	void accumulateRateScores(double tau,
		const DependentVariable * pSelectedVariable = 0,
		int selectedActor = 0);
	void accumulateRateScores(double tau,
		const DependentVariable * pSelectedVariable,
		int selectedActor, int alter);
	double basicRateScore() const;
	double settingRateScore(std::string setting) const;
	double constantCovariateScore(const ConstantCovariate * pCovariate) const;
	double changingCovariateScore(const ChangingCovariate * pCovariate) const;
	double behaviorVariableScore(const BehaviorVariable * pBehavior) const;
	double outDegreeScore(const NetworkVariable * pNetwork) const;
	double inDegreeScore(const NetworkVariable * pNetwork) const;
	double reciprocalDegreeScore(const NetworkVariable * pNetwork) const;
	double inverseOutDegreeScore(const NetworkVariable * pNetwork) const;
	double logOutDegreeScore(const NetworkVariable * pNetwork) const;
	double inverseInDegreeScore(const NetworkVariable * pNetwork) const;
	double logInDegreeScore(const NetworkVariable * pNetwork) const;
	double inversereciprocalDegreeScore(const NetworkVariable * pNetwork) const;
	double logreciprocalDegreeScore(const NetworkVariable * pNetwork) const;
	double isolateRateScore(const NetworkVariable * pNetwork,
		const std::string & effectName) const;

	// Diffusion effects
	std::map<const EffectInfo *, double> ldiffusionscores;
	std::map<const EffectInfo *, double> ldiffusionsumterms;
	
	// Maximum likelihood related

	/**
	 * Calculates the probability of the given ministep assuming that the
	 * ego of the ministep will change this variable.
	 */
	virtual double probability(MiniStep * pMiniStep) = 0;

	virtual bool validMiniStep(const MiniStep * pMiniStep,
		bool checkUpOnlyDownOnlyConditions = true) const;

	/**
	 * Returns if the observed value for the option of the given ministep
	 * is missing at either end of the period.
	 */
	virtual bool missing(const MiniStep * pMiniStep) const = 0;

	/**
	 * Returns if the given ministep is structurally determined for the period
	 */
	virtual bool structural(const MiniStep * pMiniStep) const = 0;

	/**
	 * Generates a random ministep for the given ego.
	 */
	virtual MiniStep * randomMiniStep(int ego) = 0;

	void calculateMaximumLikelihoodRateScores(int activeMiniStepCount);
	void calculateMaximumLikelihoodRateDerivatives(int activeMiniStepCount);
	double basicRateDerivative() const;

	// The number of non-basic rate effects (in the order of the Model's
	// rRateEffects for this variable), and the statistic r_k(i) of effect k
	// for actor i in the current state: the derivative of log rate(i) with
	// respect to the parameter of effect k. For maximum likelihood.
	unsigned rateEffectCount() const;
	double rateEffectStatistic(unsigned k, int i) const;
	bool rateDependsOnState() const;

	// The objective-dependent rate (effect objRate): the rate of actor i is
	// multiplied by exp(alpha * (V_i(x) - c)), where V_i is the log of the mean
	// of exp(objective function change) over all options of i, including "no
	// change" (see logMeanExpObjective), and c is a constant.
	bool objectiveRate() const { return this->lpObjectiveRateEffect != 0; }
	double objectiveRateValue(int i) const { return this->lobjectiveValues[i]; }
	// The effects of the objective function, and the first and second
	// derivatives of V_i with respect to their parameters (for the state for
	// which calculateRates was called; only if scores or derivatives,
	// respectively, are needed)
	const std::vector<const EffectInfo *> & objectiveRateEffects();
	const EffectInfo * pObjectiveRateEffect() const
		{ return this->lpObjectiveRateEffect; }
	const double * objectiveRateGradient(int i) const
	{
		return this->lobjectiveGradients.data() +
			i * this->lobjectiveEffects.size();
	}
	const double * objectiveRateHessian(int i) const
	{
		return this->lobjectiveHessians.data() +
			i * this->lobjectiveEffects.size() * this->lobjectiveEffects.size();
	}
	bool calculateObjectiveRateValues();
	// Adds the values V_i (not centred) of the actors that can make a change
	// in the current state to rSum, and their number to rCount.
	void addObjectiveRateValues(double & rSum, int & rCount);
	// Lets calculateObjectiveRateValues remember values of V_i, for use when
	// the same state recurs (as often happens in maximum likelihood)
	void rememberObjectiveRateValues();
	bool remembersObjectiveRateValues() const
		{ return this->lpObjectiveMemory != 0; }
	// A hash code of the current state of this variable
	virtual unsigned long long stateHash() = 0;
	// A random-looking 64 bit number for x (the finalizer of splitmix64)
	static unsigned long long hashCode(unsigned long long x)
	{
		x += 0x9e3779b97f4a7c15ULL;
		x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
		x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
		return x ^ (x >> 31);
	}

	void incrementAcceptances(int stepType);
	void incrementRejections(int stepType);
	void incrementAborts(int stepType);
	int acceptances(int stepType) const;
	int rejections(int stepType) const;
	int aborts(int stepType) const;

	int numberSettings() const;
	inline const std::vector<DiffusionRateEffect*>& diffusionRateEffects() const;

protected:
	/**
	 * Returns V_i(x) = log((1 / N) sum_j exp(D_ij)) for the current state x,
	 * where D_ij is the change of the objective function of the given actor
	 * for option j, options that are not permitted contribute 0 to the sum,
	 * and N is the number of options, permitted or not (so that N is constant).
	 * If gradient is not null, it receives the derivatives of V_i with respect
	 * to the parameters of the evaluation, endowment and creation effects (in
	 * this order): the expected change statistics of the choice of the actor.
	 * If hessian is not null, it receives the second derivatives (row-major):
	 * the covariances of the change statistics of the choice of the actor.
	 */
	virtual double logMeanExpObjective(int actor, double * gradient,
		double * hessian = 0) = 0;

	/**
	 * Stores in *pValue V_i of the given actor in the current state, if it was
	 * calculated for the rates in this state; otherwise returns false.
	 */
	bool currentLogMeanExpObjective(int actor, double * pValue) const;

	/**
	 * Calculates V_i for all actors, with gradients and second derivatives if
	 * needed (null otherwise), by updating a table of all options of all
	 * actors. If only this variable changed since the last call
	 * (othersChanged false), this updates only entries that may be different.
	 * Returns false, calculating nothing, if this is not possible for this
	 * variable; then logMeanExpObjective is used.
	 */
	virtual bool updateObjectiveTable(bool othersChanged, double * values,
		double * gradients, double * hessians)
	{
		return false;
	}

	/**
	 * Finds the actors whose options may have other objective function changes
	 * since this variable had the given modification count, if no other
	 * variable changed. Returns false if this can be any actor.
	 */
	virtual bool affectedActors(int count, std::vector<char> * pAffected) const
	{
		return false;
	}

	inline EpochSimulation * pSimulation() const;
	void simulatedDistance(int distance);
	void invalidateRates();
	void successfulChange(bool success);
	int stepType() const;
	void getStepType();
	double settingRate() const;
	// A two-dimensional array of tie flip and behavior change contributions to effects.
	std::map<const EffectInfo *, std::vector<double> > * lpChangeContribution;

	Setting** lsettings;
private:
	// See pUndoLog()
	std::vector<MLUndoRecord> * lpUndoLog {};
	void initializeFunction(Function * pFunction,
		const std::vector<EffectInfo *> & rEffects) const;

	bool constantRates() const;
	bool updateObjectiveRateState(bool * pOthersChanged, int * pOwnCount);

	/**
	 * Returns a hash code of the part of the current state of this variable on
	 * which V_i of the given actor depends (at least). To be called after
	 * stateHash.
	 */
	virtual unsigned long long localStateHash(int actor) const = 0;
	void accumulateObjectiveRateScores(double tau, bool selected,
		int selectedActor);
	void calculateObjectiveRateSumTerms();
	void calculateSimpleObjectiveRates();
	double calculateRate(int i);
	double structuralRate(int i) const;
	double diffusionRate(int i) const;
	double behaviorVariableRate(int i) const;
	void updateCovariateRates();
	void calculateScoreSumTerms();

	// A simulation of the actor-based model, which owns this variable
	EpochSimulation * lpSimulation;

	// The underlying set of actors
	const SimulationActorSet * lpActorSet;

	// The current period (in [0, observations - 2])
	int lperiod {};

	// The total rate of change summed over all actors
	double ltotalRate {};

	// The rate of change factor excepting settingsrate
	double lnonSettingsRate {};

	// The rate of change for each actor
	double * lrate {};

	// The basic rate parameter for the current period
	double lbasicRate {};

	// The setting rate parameters for the current period. Order matches the
	// data object. Only for network variables.
	// double * lsettingRates {};

	// The scaled setting rate parameters for the current period.
	// Order matches the data object. Only for network variables.
	double * lsettingProbs {};

	// The number of settings for this variable.
	// Only non zero for network variables.
	int lnumberSettings {};

	// The type of step in the setting context. -1 if using basic rate or
	// universal setting;
	int lstepType {};

	// The covariate-based component of the rate function per each actor
	double * lcovariateRates {};

	// Parameters for rate effects depending on constant covariates
	std::map<const ConstantCovariate *, double> lconstantCovariateParameters;

	// Parameters for rate effects depending on changing covariates
	std::map<const ChangingCovariate *, double> lchangingCovariateParameters;

	// Parameters for rate effects depending on behavior variables
	std::map<const BehaviorVariable *, double> lbehaviorVariableParameters;

	// The structural rate effects. Currently, there are four types of
	// structural rate effects, namely, the out-degree, in-degree,
	// reciprocal degree, and inverse out-degree effects.

	std::vector<StructuralRateEffect *> lstructuralRateEffects;

	// The diffusion rate effects.
	std::vector<DiffusionRateEffect *> ldiffusionRateEffects;

	// What rateEffectStatistic needs, per rate effect in the order of the
	// Model's rRateEffects (one of the pointers is set).
	struct RateEffectTerm
	{
		const ConstantCovariate * pConstantCovariate {};
		const ChangingCovariate * pChangingCovariate {};
		const BehaviorVariable * pBehaviorVariable {};
		const StructuralRateEffect * pStructuralEffect {};
		DiffusionRateEffect * pDiffusionEffect {};
		bool objective {};
	};
	std::vector<RateEffectTerm> lrateEffectTerms;

	// Scores for the rate effects of zero degrees (outIsoRate, inIsoRate,
	// isoRate), with the sum terms for the scores (also for model type B).
	struct IsolateRateScore
	{
		const NetworkVariable * pNetworkVariable {};
		std::string effectName;
		const StructuralRateEffect * pEffect {};
		// The statistics of all actors when the rates were calculated. The
		// scores are updated after the ministep, which may have changed the
		// degree of the selected actor.
		std::vector<double> statistics;
		double score {};
		double sumTerm {};
		double modelBSumTerm {};
	};
	std::vector<IsolateRateScore> lisolateRateScores;

	// The objective-dependent rate effect (0 if not in the model), and V_i
	// (logMeanExpObjective, minus lobjectiveCentre) per actor for the current
	// state
	const EffectInfo * lpObjectiveRateEffect {};
	// The constant subtracted from V_i: the internal effect parameter / 100.
	// It only changes the meaning of the basic rate, which is the rate for
	// V_i equal to this constant (as centering a covariate does).
	double lobjectiveCentre {};
	std::vector<double> lobjectiveValues;
	// The rates without the objective function (see
	// calculateSimpleObjectiveRates), and exp(alpha times the values)
	std::vector<double> lobjectiveConstantRates;
	std::vector<double> lobjectiveFactors;
	// The gradients of V_i: actors x effects (evaluation, endowment, creation)
	std::vector<double> lobjectiveGradients;
	// The second derivatives of V_i: actors x effects x effects
	std::vector<double> lobjectiveHessians;
	std::vector<const EffectInfo *> lobjectiveEffects;
	// The modification counts of all variables for which the values (and
	// gradients) were calculated
	std::vector<int> lobjectiveStateCounts;
	std::vector<char> laffectedActors;
	bool lobjectiveValuesValid {};
	bool lobjectiveGradientsValid {};
	bool lobjectiveHessiansValid {};
	// The remembered values of V_i: a table of (hash code, value), where a new
	// value replaces an older one in the same place. The code includes the
	// parameters, the model and data objects, the period, and the number
	// lobjectiveMemoryNumber, which increases when the set of active actors
	// changes. So the table (one per thread) can be used by all simulations.
	// Null if values are not remembered.
	std::vector<std::pair<unsigned long long, double> > *
		lpObjectiveMemory {};
	unsigned long long lobjectiveMemoryNumber {};
	// Sum_i lambda_i V_i, and per effect Sum_i lambda_i dV_i / d parameter
	double lobjectiveSumTerm {};
	std::vector<double> lobjectiveGradientSumTerms;

	// The evaluation function for this variable
	Function * lpEvaluationFunction;

	// The endowment function for this variable
	Function * lpEndowmentFunction;

	// The creation function for this variable
	Function * lpCreationFunction;

	// The distance of this variable from the observed data at the beginning
	// of the current period

	int lsimulatedDistance {};

	// The score for the basic rate parameter for this variable for this period
	double lbasicRateScore {};

	// The derivative for the basic rate parameter for this variable for
	// this period
	double lbasicRateDerivative {};

	// The scores for the setting basic rate parameters for this variable
	// for this period. Only for network variables.
	std::map<std::string, double> lsettingRateScores;

	// Scores for rate effects depending on constant covariates
	std::map<const ConstantCovariate *, double> lconstantCovariateScores;

	// Scores for rate effects depending on changing covariates
	std::map<const ChangingCovariate *, double> lchangingCovariateScores;

	// Scores for rate effects depending on behavior variables
	std::map<const BehaviorVariable *, double> lbehaviorVariableScores;

	// Scores for rate effects depending on out degree
	std::map<const NetworkVariable *, double> loutDegreeScores;

	// Scores for rate effects depending on in degree
	std::map<const NetworkVariable *, double> linDegreeScores;

	// Scores for rate effects depending on reciprocal degree
	std::map<const NetworkVariable *, double> lreciprocalDegreeScores;

	// Scores for rate effects depending on inverse degree
	std::map<const NetworkVariable *, double> linverseOutDegreeScores;

	// Scores for rate effects depending on log degree
	std::map<const NetworkVariable *, double> llogOutDegreeScores;

	// Scores for rate effects depending on inverse in degree
	std::map<const NetworkVariable *, double> linverseInDegreeScores;

	// Scores for rate effects depending on log in degree
	std::map<const NetworkVariable *, double> llogInDegreeScores;

	// Scores for rate effects depending on inverse reciprocal degree
	std::map<const NetworkVariable *, double> linversereciprocalDegreeScores;

	// Scores for rate effects depending on log reciprocal degree
	std::map<const NetworkVariable *, double> llogreciprocalDegreeScores;

	// Sum term for scores for rate effects depending on constant covariates
	std::map<const ConstantCovariate *, double> lconstantCovariateSumTerm;

	// Sum term for scores for rate effects depending on changing covariates
	std::map<const ChangingCovariate *, double> lchangingCovariateSumTerm;

	// Sum term for scores for rate effects depending on behavior variables
	std::map<const BehaviorVariable *, double> lbehaviorVariableSumTerm;

	// Sum term for scores for rate effects depending on out degree
	std::map<const NetworkVariable *, double> loutDegreeSumTerm;

	// Sum term for scores for rate effects depending on in degree
	std::map<const NetworkVariable *, double> linDegreeSumTerm;

	// Sum term for scores for rate effects depending on reciprocal degree
	std::map<const NetworkVariable *, double> lreciprocalDegreeSumTerm;

	// Sum term for scores for rate effects depending on inverse degree
	std::map<const NetworkVariable *, double> linverseOutDegreeSumTerm;

	// Sum term for scores for rate effects depending on log degree
	std::map<const NetworkVariable *, double> llogOutDegreeSumTerm;

	// Sum term for scores for rate effects depending on inverse degree
	std::map<const NetworkVariable *, double> linverseInDegreeSumTerm;

	// Sum term for scores for rate effects depending on log degree
	std::map<const NetworkVariable *, double> llogInDegreeSumTerm;

	// Sum term for scores for rate effects depending on inverse reciprocal degree
	std::map<const NetworkVariable *, double> linversereciprocalDegreeSumTerm;

	// Sum term for scores for rate effects depending on log reciprocal degree
	std::map<const NetworkVariable *, double> llogreciprocalDegreeSumTerm;

	// Sum term for model B scores for rate effects depending on constant
	// covariates
	std::map<const ConstantCovariate *, double> lconstantCovariateModelBSumTerm;

	// Sum term for model B scores for rate effects depending on changing
	// covariates
	std::map<const ChangingCovariate *, double> lchangingCovariateModelBSumTerm;

	// Sum term for model B scores for rate effects depending on behavior
	// variables
	std::map<const BehaviorVariable *, double> lbehaviorVariableModelBSumTerm;

	// Sum term for model B scores for rate effects depending on out degree
	std::map<const NetworkVariable *, double> loutDegreeModelBSumTerm;

	// Sum term for model B scores for rate effects depending on inverse degree
	std::map<const NetworkVariable *, double> linverseOutDegreeModelBSumTerm;

	// Sum term for model B scores for rate effects depending on log degree
	std::map<const NetworkVariable *, double> llogOutDegreeModelBSumTerm;

	// Sum term for model B scores for rate effects depending on inverse in degree
	std::map<const NetworkVariable *, double> linverseInDegreeModelBSumTerm;

	// Sum term for model B scores for rate effects depending on log in degree
	std::map<const NetworkVariable *, double> llogInDegreeModelBSumTerm;

	// Indicates if the rates are valid and shouldn't be recalculated
	// provided that the rates are constant during the period.

	int lvalidRates {};

	// flag to indicate we gave up on a step due to uponly and other filters
	bool lsuccessfulChange {};

	std::vector <int> lacceptances {};
	std::vector <int> lrejections {};
	std::vector <int> laborts {};

};


// ----------------------------------------------------------------------------
// Section: Inline methods
// ----------------------------------------------------------------------------

/**
 * Returns the actor-based model owning this variable.
 */
EpochSimulation * DependentVariable::pSimulation() const
{
	return this->lpSimulation;
}


/**
 * Returns the set of actors underlying this dependent variable.
 */
const SimulationActorSet * DependentVariable::pActorSet() const
{
	return this->lpActorSet;
}


/**
 * Returns the evaluation function of this variable.
 */
const Function * DependentVariable::pEvaluationFunction() const
{
	return this->lpEvaluationFunction;
}


/**
 * Returns the endowment function of this variable.
 */
const Function * DependentVariable::pEndowmentFunction() const
{
	return this->lpEndowmentFunction;
}


/**
 * Returns the tie creation function of this variable.
 */
const Function * DependentVariable::pCreationFunction() const
{
	return this->lpCreationFunction;
}

/**
 * Returns the index of the current period.
 */
int DependentVariable::period() const
{
	return this->lperiod;
}


/**
 * Returns the basic rate parameter for the current period.
 */
double DependentVariable::basicRate() const
{
	return this->lbasicRate;
}

inline const std::vector<DiffusionRateEffect*>& DependentVariable::diffusionRateEffects() const {
    return ldiffusionRateEffects;
}

}

#endif /*DEPENDENTVARIABLE_H_*/
