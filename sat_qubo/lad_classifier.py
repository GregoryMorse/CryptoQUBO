from .factoring_qubo import *
import numpy as np

def test_lad_classifier():
  import numpy as np
  food_item_data = np.array([[0,1,0,1,0,1,1,0],
                           [1,0,1,0,1,0,1,0],
                           [0,0,0,1,1,1,0,0],
                           [1,1,0,1,0,1,0,1],
                           [1,1,0,1,1,0,0,1],
                           [0,0,1,0,1,0,1,0],
                           [0,1,1,0,1,0,0,1]], dtype=np.bool_)
  headache = np.array([1,0,0,0,1,0,1], dtype=np.bool_)
  X, y, feature_names = food_item_data, headache, ["FoodItem" + str(i) for i in range(food_item_data.shape[1])]
  from sklearn import datasets
  iris = datasets.load_iris()
  #X, y, feature_names = iris.data, iris.target, iris.feature_names
  print(iris.target)
  print(X.shape, y.shape)
  lad = QUBOLADClassifier(feature_names=feature_names)
  lad.fit(X, y)
  print(lad.predict(X), lad.score(X, y))
  print(lad.format_booleqs())
  lad = QUBOLADClassifier(feature_names=feature_names, use_ilp=True)
  lad.fit(X, y)
  print(lad.predict(X), lad.score(X, y))
  print(lad.format_booleqs())

class QUBOLADClassifier:
  def __init__(self, feature_names=None, use_ilp=False):
    self.feature_names = feature_names
    self.binarizer_params = None
    self.use_ilp = use_ilp
  """Binarizer for LAD classifier.
  This routine allows for convienent binarization of a single feature prior
  to LAD classification preventing binarization from influencing
  the algorithm.  It is recommended to use binarize instead of this routine,
  unless the parameters such as the minimum and maximum or cut points are already known.

  Parameters
  ----------
  data : array-like, shape (n_samples, n_features)
      The training input samples.
  method : string, default='minimumdifferentiated'
      Either 'minimumdifferentiated', 'equaldivisons'
      or 'equaldistribution'.
  divisions : int, default=10
      The number of divisions for 'equaldivisions' method.
      It should be greater than or equal to 2.
  mn : float or int, default=-1
      The minimum for the division boundary when using 'equaldivisions'.
  mx : float or int, default=-1
      The maximum for the division boundary when using 'equaldivisions'.
  splitpoints : list, default=[]
      The list of cut points as 2-tuples for start of interval and end of interval,
      and ideally should be continuous without any gaps.  The first and last interval,
      are computed in a one sided manner.  For 'equaldistribution' and
      'minimumdifferentiated' methods only.  If only 2 cut points, then a single
      binary feature will be used as it is sufficient for this special case.
  binarymode : bool, default=True
      This is True if opting for binary features only, otherwise if False, then the
      features will be discretized as numbers from 0 to the number of cut points minus 1
      except in the case of only 2 cut points where there is no difference for this parameter.
  interval : bool, default=True
      This is True if non-overlapping mutually exclusive intervals should be used,
      otherwise False for levels which use only monotonically increasing inequalities.
      In the case of only 2 cut points, this parameter makes no difference.

  Returns
  -------
  conditions : list
      Returns list of binarized sub-features for the provided feature which can be
      converted to a numpy array and transposed if they will be used in the LADClassifier.
  """
  def binarizer(data, method='minimumdifferentiated', divisions=10,
                mn=-1, mx=-1, splitpoints=[], binarymode=True, interval=True):
      #2 cut points uses a special reduction to binary because of mutual exclusivity of the values in each division
      if method == 'equaldivisions':
          dist = (mx - mn) / divisions
          if dist == 0 or divisions == 1:
              cond = [np.ones(len(data), dtype=np.bool_)]
          elif binarymode:
              cond = [((data >= mn + dist * j) if j != 0 else True) &
                    ((data < mn + dist * (j+1)) if j != divisions-1 and interval else True) for j in range(0 if interval or divisions==2 else 1, 1 if divisions==2 else divisions)]
          else:
              cond = np.zeros(len(data), dtype=np.uint32)
              for j in range(0 if interval or divisions==2 else 1, 1 if divisions==2 else divisions):
                  cond[((data >= mn + dist * j) if j != 0 else True) &
                        ((data < mn + dist * (j+1)) if j != divisions-1 and interval else True)] = j
                  #cond[~(((data >= mn + dist * j) if j != 0 else True) &
                  #     ((data < mn + dist * (j+1)) if j != divisions-1 else True))] = j + divisions
      else:
          if len(splitpoints) <= 1:
              cond = [np.ones(len(data), dtype=np.bool_)]
          elif binarymode:
              cond = [((data >= splitpoints[j][0]) if j != 0 else True) &
                        ((data < splitpoints[j][1]) if j != len(splitpoints)-1 and interval else True) for j in range(0 if interval or divisions==2 else 1, 1 if len(splitpoints)==2 else len(splitpoints))]
          else:
              cond = np.zeros(len(data), dtype=np.uint32)
              for j in range(0 if interval or divisions==2 else 1, 1 if len(splitpoints)==2 else len(splitpoints)):
                  cond[((data >= splitpoints[j][0]) if j != 0 else True) &
                        ((data < splitpoints[j][1]) if j != len(splitpoints)-1 and interval else True)] = j
                  #cond[~(((data >= splitpoints[j][0]) if j != 0 else True) &
                  #     ((data < splitpoints[j][1]) if j != len(splitpoints)-1 else True))] = j + len(splitpoints)
      return cond
  #equal divisions, equal distribution, minimum differentiated ranges in output
  #['equaldivisions', 'equaldistribution', 'minimumdifferentiated']

  """Automatic Binarizer for LAD classifier.
  This routine allows for convienent binarization of data prior
  to LAD classification preventing binarization from influencing
  the algorithm.  This routine guides the process by computing the
  method parameters before binarizing with the binarizer function,
  as well as providing readable feature names.

  Parameters
  ----------
  data : array-like, shape (n_samples, n_features)
      The training input samples.
  name : string
      The feature name.
  y : array-like, shape (n_samples,)
      The target values. An array of int.
  method : string, default='minimumdifferentiated'
      Either 'minimumdifferentiated', 'equaldivisons'
      or 'equaldistribution'.
  divisions : int, default=10
      The number of divisions for 'equaldivisions' and 'equaldistribution' methods.
      It should be greater than or equal to 2.
  binarymode : bool, default=True
      This is True if opting for binary features only, otherwise if False, then the
      features will be discretized as numbers from 0 to the number of cut points minus 1
      except in the case of only 2 cut points where there is no difference for this parameter.
  interval : bool, default=True
      This is True if non-overlapping mutually exclusive intervals should be used,
      otherwise False for levels which use only monotonically increasing inequalities.
      In the case of only 2 cut points, this parameter makes no difference.

  Returns
  -------
  (binarizer_values, conditions, feature_names) : (list, list, list)
      Returns 3 lists, the first with the binarizer parameter for the given feature.
      The second is the binarized features which can be converted to a numpy array and transposed
      if they will be used in the LADClassifier.
      The third is the readable list of feature names corresponding to each generated feature,
      based on the name provided.
  """
  def binarize(data, name, y, method='minimumdifferentiated', divisions=10, binarymode=True, interval=True):
      if method == 'equaldivisions':
          mn, mx = min(data), max(data)
          dist = (mx - mn) / divisions
          binvals = {'method':method, 'divisions':divisions, 'mn':mn, 'mx':mx, 'binarymode':binarymode}
          featnames = [name + ('>=' + str(round(mn + dist * j, 2)) if j != 0 else '') +
                    ('<' + str(round(mn + dist * (j+1), 2)) if j != divisions-1 else '')
                    for j in range(divisions)]
      elif method == 'equaldistribution': #need to handle splits on equivalence groups, right now redundant or duplicate values possible
          sz, sorted = len(data), np.sort(data)
          divs = [(sorted[int(sz * j / divisions)], sorted[int(sz * (j+1) / divisions)-(1 if j == divisions-1 else 0)])
                  for j in range(divisions)]
          binvals = {'method':method, 'divisions': len(divs), 'splitpoints':divs, 'binarymode':binarymode}
          featnames = [name + ('>=' + str(round(divs[j][0], 2)) if j != 0 else '') +
                    ('<' + str(round(divs[j][1], 2)) if j != len(divs)-1 else '')
                    for j in range(len(divs))]
      elif method == 'minimumdifferentiated':
          sorted = list(zip(data, y))
          sorted.sort()
          divs, featnames = [], []
          #cannot ignore duplicate values or could wrongly collapse to single division
          lastval, x = sorted[0], 1
          while x <= len(sorted):
              nextval = sorted[x] if x != len(sorted) else lastval
              while x < len(sorted) - 1:
                  if sorted[x][0] != sorted[x+1][0]: break
                  if sorted[x][1] != sorted[x+1][1]: nextval = (nextval[0], None)
                  x += 1
              if x == len(sorted) and len(divs) != 0 or lastval[1] is None or nextval[1] != lastval[1] and nextval[0] != lastval[0]:
                  divs.append((lastval[0], nextval[0]))
                  #condarr.append((data >= lastval[0]) & (data <= sorted[x][0]))
                  featnames.append(name + (('>=' + str(round(lastval[0], 2))) if len(divs) != 1 else '') +
                                    ('<' + str(round(nextval[0], 2)) if x != len(sorted) else ''))
                  lastval = nextval
              x += 1
          binvals = {'method':method, 'divisions':len(divs), 'splitpoints':divs, 'binarymode':binarymode}
      if binvals['binarymode']: featnames = [['!' + x, x] for x in featnames] #for True/False values that were binarized this way, False will come first then True due to 0/1 ordering
      #else: featnames.extend(['!' + x for x in featnames])
      return binvals, QUBOLADClassifier.binarizer(data, **binvals), featnames
  """All data binarizer for LAD classifier.
  This routine allows for convienent binarization of all data prior
  to LAD classification preventing binarization from influencing
  the algorithm.  This routine guides the process by computing the
  method parameters before binarizing with the binarizer function.

  Parameters
  ----------
  X : array-like, shape (n_samples, n_features)
      The training input samples.
  y : array-like, shape (n_samples,)
      The target values. An array of int.
  feature_names : list of string, default=None
      The feature names for each feature in X.  If None is passed,
      it will automatically label features 1...N as 'Feature1', 'Feature2', ..., 'FeatureN'.
  binarizer_params : dict, default=None
      The parameters which will be passed to binarize, containing any parameters from:
      'method', 'divisions', 'binarymode', 'interval'.

  Returns
  -------
  (X_new, feature_names, binarizer_values, bounds) : (array, list, list, list)
      Returns an array and 3 lists, the first with the binarized features as a numpy array
      and already transposed for use in the LADClassifier.  The second is the readable list
      of feature names corresponding to each generated feature, based on the names provided.
      into the binarizer parameter for the given feature.  The third is the binarizer
      parameters for the given features.  The last is the shape of all of the generated features.
  """
  def binarizeall(X, y, feature_names=None, binarizer_params=None):
      feature_names = ['Feature' + str(x+1) for x in range(X.shape[1])] if feature_names is None else feature_names
      condarr, featnames, binvals, bounds = [], [], [], []
      for i in range(X.shape[1]):
          if X[:,i].dtype.type is bool or X[:,i].dtype.type is np.bool_:
              condarr.append(X[:,i]), featnames.append(['!' + feature_names[i], feature_names[i]]), binvals.append(None), bounds.append(2)
          else:
              binparams = {} if binarizer_params is None else (binarizer_params[i] if type(binarizer_params) is list else binarizer_params)
              vals, conds, feats = QUBOLADClassifier.binarize(X[:,i], feature_names[i], y, **binparams)
              binvals.append(vals)
              if vals['binarymode']:
                  condarr.extend(conds), featnames.extend(feats), bounds.extend([2] * len(conds))
              else:
                  condarr.append(conds), featnames.append(feats), bounds.append(vals['divisions']) #* 2
              #mutex.append(np.arange(len(condarr)-len(conds), len(condarr)))
      return np.array(condarr).transpose(), featnames, binvals, bounds
  """All data post-binarizer for LAD classifier.
  This routine allows for convienent post-binarization of data
  which has not yet been binarized, but previous representative data
  has been binarized and its parameters will be used to binarize this data.
  Typically useful when binarizing the training data, then post-binarizing the test data.

  Parameters
  ----------
  X : array-like, shape (n_samples, n_features)
      The training input samples.
  binarizer_values : dict, default=None
      The parameters which will be passed to binarizer, containing any parameters from:
      'method', 'divisions', 'mn', 'mx', 'splitpoints', 'binarymode', 'interval'.

  Returns
  -------
  X_new : array
      Returns an array with the post-binarized features as a numpy array
      and already transposed for use in the LADClassifier.
  """
  def postbinarize(X, binarizer_values):
      condarr = []
      for i in range(X.shape[1]):
          if binarizer_values[i] is None:
              condarr.append(X[:,i])
          elif binarizer_values[i]['binarymode']:
              condarr.extend(QUBOLADClassifier.binarizer(X[:,i], **binarizer_values[i]))
          else:
              condarr.append(QUBOLADClassifier.binarizer(X[:,i], **binarizer_values[i]))
      return np.array(condarr).transpose()
  def lad_classifier_ilp_fit(self, X, y, classes):
    import numpy as np
    from scipy.optimize import linprog
    n_features = X.shape[1]
    n_classes = classes.shape[0]
    import settrie
    formulae = {c: settrie.SetTrie() for c in classes}
    for u in range(len(X)):
      num_in_class = np.count_nonzero(y[u:u+1] == y)-1
      Aub, Bub, c = [], [], [0]*n_features+[-1]*num_in_class
      Zw = 0
      for w in range(len(X)):
        if u == w: continue
        yconds = []
        for j in range(n_features):
          yconds.append(1 if X[u,j] != X[w,j] else 0)      
        if y[u] != y[w]:
          Aub.append([-y for y in yconds] + [0]*num_in_class); Bub.append(-1)
        else:
          Dw = sum(yconds)
          Aub.append(yconds + [Dw if idx==Zw else 0 for idx in range(num_in_class)]); Bub.append(Dw)
          Aub.append([-y for y in yconds] + [-1 if idx==Zw else 0 for idx in range(num_in_class)]); Bub.append(-1)
          Zw += 1
      res = linprog(c, Aub, Bub, None, bounds=(0, 1), method="highs", integrality=1)
      newres = [(X[u,j], j) for j in range(n_features) if res.x[j]]
      if not formulae[y[u]].hassuperset(newres): formulae[y[u]].add(newres)
    return formulae
  def lad_classifier_fit(self, X, y, classes): #X is (n_samples, n_features) and y is (n_samples,)
    import numpy as np
    n_features = X.shape[1]
    n_classes = classes.shape[0]
    lbls = {}
    import settrie
    formulae = {c: settrie.SetTrie() for c in classes}
    for u in range(len(X)):
      prods, conds = [], []
      for w in range(len(X)):
        if u == w: continue
        prod = []
        for j in range(n_features):
          if X[u,j] != X[w,j]:
            if not j in lbls: lbls[j] = make_sym("x" + str(j))[0]
            prod.append(lbls[j])
        if len(prod) == 0: continue
        if y[u] == y[w]: #same labels or Omega+ #conjunction of 1-y_j
          prods.append(prod)
        else: #different labels or Omega- #disjunction of y_j easy reduction by CNF formulation
          conds.append(prod) #note: two rows of different classes but exact identical data is obviously impossible to satisfy, so ignore it
      #QUBO generation
      #we change from a MAX to MIN problem by negating the product into a sum
      #the conditions must be given penalty weights which are logically the correlated to len(prods)!
      #prodbits = [make_sym("p" + str(j))[0] for j in range(len(prods))]
      varmap = {}
      for x in lbls:
        varmap[lbls[x]] = len(varmap)+1
      #for x in prodbits:
      #  varmap[x] = len(varmap)+1
      cnf = [[varmap[z] for z in x] for x in conds]
      #cnf += [[varmap[z] for z in x] + [-varmap[prodbits[i]]] for i, x in enumerate(prods)]
      #print(varmap, conds, prods, cnf)
      #print({varmap[x]: x for x in varmap})
      bqm, const, varmapq, submapq = max_ksat_to_qubo([frozenset(x) for x in cnf], {varmap[x]: x for x in varmap}, False)
      for key in bqm:
        bqm[key] *= len(prods) #adding the logical penalty amount, could look at worst case of each conjunction encoding also sum(len(x) for x in prods)
      const *= len(prods)
      #for i, prod in enumerate(prods):
      #  for x in prod:
      #    bqm, const = max_two_sat_qubo([-varmap[x], varmap[prodbits[i]]], {varmap[x]: x for x in varmap}, bqm, const)
      #for x in prodbits: add_bqm(bqm, (x, x), len(prods))
      #for prod in prods:
      #  for x in prod:
      #    for z in prod:
      #      add_bqm(bqm, (x, z), 1)
      for prod in prods: #now add disjunctions using trivial concept that (1-a)(1-b)(1-c)(1-d)(1-e) is a minimization of a+b+c+d+e - not really though
        for x in prod:
          add_bqm(bqm, (x, x), 1)
      print(const)
      _, res = do_qbsolv(bqm, None)
      print(res)
      newres = [(X[u,j], j) for j in sorted(lbls) if res[lbls[j]]]
      if not formulae[y[u]].hassuperset(newres): formulae[y[u]].add(newres)
    return formulae
  def _fit(self, X, y, classes):
    return self.lad_classifier_fit(X, y, classes) if not self.use_ilp else self.lad_classifier_ilp_fit(X, y, classes)
  def fit(self, X, y):
    condarr, self.featnames_, self.binarizer_values_, self.bounds_ = QUBOLADClassifier.binarizeall(X, y, self.feature_names, self.binarizer_params)
    self.outtype_ = y.dtype
    if y.ndim == 1:
      self.n_outputs_ = 1
      self.classes_ = np.unique(y)
      self.n_classes_ = self.classes_.shape[0]
      self.formulae = self._fit(condarr, y, self.classes_)
    else:
      self.n_outputs_ = y.shape[1]
      self.classes_ = []
      self.n_classes_ = []
      self.formulae = []
      for k in range(self.n_outputs_):
          classes_k = np.unique(y[:, k])
          self.classes_.append(classes_k)
          self.n_classes_.append(classes_k.shape[0])
          self.formulae.append({}) #(prefer positive, positive patterns, negative patterns)
      for k in range(self.n_outputs_):
          self.formulae[k] = self._fit(condarr, y[:, k], self.classes_[k])
    return self
  def _predict(self, X, eqs):
    sz = len(X)
    out = np.zeros(sz, dtype=np.bool_)
    for y in eqs:
      if len(y) == 0: continue
      col = np.ones(sz, dtype=np.bool_)
      for z in y:
        col = np.logical_and(col, X[:,z[1]] == z[0])
      out = np.logical_or(out, col)
    return out
  def predict(self, X):
    X_ = QUBOLADClassifier.postbinarize(X, self.binarizer_values_)
    if type(self.n_classes_) is list:
      out = np.zeros((len(X), len(self.formulae)), dtype=self.outtype_)
      for n, booleqs in enumerate(self.formulae):
          cumpreds = np.zeros(len(X), dtype=np.bool_)
          for k in booleqs:
              preds = self._predict(X_, self.formulae[k])
              out[preds, n] = k
              cumpreds = np.logical_or(preds, cumpreds)
          out[~cumpreds, n] = None
    else:
      out = np.zeros(len(X), dtype=self.outtype_)
      cumpreds = np.zeros(len(X), dtype=np.bool_)
      for k in self.formulae:
        preds = self._predict(X_, self.formulae[k])
        out[preds] = k
        cumpreds = np.logical_or(preds, cumpreds)
      #out[~cumpreds] = None
    return out
  def score(self, X, y, sample_weight=None):
    from sklearn.metrics import confusion_matrix, accuracy_score
    preds = self.predict(X)
    print(confusion_matrix(y, preds))
    return accuracy_score(y, preds, sample_weight=sample_weight)
  def format_booleqs(self):
    return [str(c) + ": " + '|'.join('&'.join(self.featnames_[x[1]][x[0]] for x in clause) for clause in self.formulae[c]) for c in self.formulae]
if __name__ == '__main__':
    test_lad_classifier() 
